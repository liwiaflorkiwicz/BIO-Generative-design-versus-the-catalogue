"""Stage 04 — the generative arm: ChemGPT, fine-tuned and then optimised.

Two things here are not the obvious implementation, and both are deliberate.

**Tokenisation is done by explicit vocabulary lookup, never by calling the
tokenizer on a string.** ChemGPT's tokenizer is WordPiece *over* SELFIES
tokens. Handed ``"[C][=C][Branch1]"`` it will happily split an unrecognised
token into subword pieces -- ``[Bran`` + ``##ch`` + ``##1]`` -- without
raising, without emitting ``[UNK]``, and without any signal that the
pretrained chemistry has just been destroyed. That is precisely how the first
attempt failed. Here every SELFIES token is looked up in the vocabulary
directly and a miss is a hard error, so the failure cannot recur silently.

**The model is optimised against the QSAR, not merely fine-tuned on actives.**
The research question is whether a generator beats a catalogue *under an equal
budget against the same surrogate*. Fine-tuning on actives and scoring
afterwards does not test that, which is why the first attempt never observed
exploitation. The loop here samples, scores, keeps the best slice, and
retrains on it -- classic hill-climbing, the cheapest honest way to put
optimisation pressure on a surrogate.

A free control falls out of the design: the molecules sampled in round 1 come
from the model immediately after fine-tuning, before any optimisation
pressure. They are the "fine-tuned only" control arm at no extra cost.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset

from . import config
from .chemutils import split_selfies, smiles_to_selfies, standardize_smiles

SPECIALS = ("[CLS]", "[SEP]", "[PAD]", "[UNK]", "[MASK]")
MAX_LEN = 150


# --------------------------------------------------------------------------
# model loading
# --------------------------------------------------------------------------
def load_generator(model_name: str | None = None, *, n_threads: int = 8):
    """Load ChemGPT and wire up the special tokens it ships without.

    The published config carries GPT-2's ``bos/eos_token_id = 50256``, far
    outside this model's 684-token vocabulary. Left alone, generation never
    terminates properly.
    """
    from transformers import AutoModelForCausalLM, AutoTokenizer

    torch.set_num_threads(n_threads)
    model_name = model_name or config.GENERATOR_MODEL
    tokenizer = AutoTokenizer.from_pretrained(model_name)
    model = AutoModelForCausalLM.from_pretrained(model_name)

    vocab = tokenizer.get_vocab()
    missing = [t for t in SPECIALS if t not in vocab]
    if missing:
        raise RuntimeError(f"vocabulary is missing special tokens: {missing}")
    model.config.bos_token_id = vocab["[CLS]"]
    model.config.eos_token_id = vocab["[SEP]"]
    model.config.pad_token_id = vocab["[PAD]"]
    return model, tokenizer, vocab


def encode_selfies(selfies: str, vocab: dict[str, int]) -> list[int]:
    """SELFIES string -> token ids, by direct lookup.

    Raises on an unknown token. This is the guard rail: silence here is what
    destroyed the first attempt.
    """
    ids = [vocab["[CLS]"]]
    for token in split_selfies(selfies):
        if token not in vocab:
            raise KeyError(
                f"SELFIES token {token!r} is not in the model vocabulary. "
                "Do NOT resize the embeddings -- this means the selfies "
                "version does not match ChemGPT's alphabet (see docs/00)."
            )
        ids.append(vocab[token])
    ids.append(vocab["[SEP]"])
    return ids


def decode_ids(ids, inv_vocab: dict[int, str]) -> str:
    """Token ids -> SELFIES string, dropping specials."""
    out = []
    for i in ids:
        token = inv_vocab.get(int(i))
        if token is None or token in SPECIALS:
            if token == "[SEP]":
                break
            continue
        out.append(token)
    return "".join(out)


# --------------------------------------------------------------------------
# fine-tuning
# --------------------------------------------------------------------------
class SelfiesDataset(Dataset):
    def __init__(self, smiles_list, vocab, max_len: int = MAX_LEN):
        self.examples, self.skipped = [], 0
        for smi in smiles_list:
            selfies = smiles_to_selfies(smi)
            if not selfies:
                self.skipped += 1
                continue
            ids = encode_selfies(selfies, vocab)
            if len(ids) <= max_len:
                self.examples.append(ids)
            else:
                self.skipped += 1

    def __len__(self):
        return len(self.examples)

    def __getitem__(self, i):
        return self.examples[i]


def _collate(batch, pad_id: int):
    """Pad to the longest sequence in the batch, not to a fixed length.

    Worth doing: SELFIES lengths vary widely and fixed padding to 150 would
    waste roughly half of every training step on this CPU.
    """
    longest = max(len(x) for x in batch)
    input_ids = torch.full((len(batch), longest), pad_id, dtype=torch.long)
    attention = torch.zeros((len(batch), longest), dtype=torch.long)
    for i, ids in enumerate(batch):
        input_ids[i, :len(ids)] = torch.tensor(ids, dtype=torch.long)
        attention[i, :len(ids)] = 1
    labels = input_ids.masked_fill(attention == 0, -100)   # ignore pad in loss
    return input_ids, attention, labels


def fine_tune(model, vocab, smiles_list, *, epochs: int = 10,
              batch_size: int = 32, lr: float = 8e-5, max_steps: int | None = None,
              label: str = "fine-tune", verbose: bool = True) -> dict:
    """Train on a set of molecules and return the loss history."""
    dataset = SelfiesDataset(smiles_list, vocab)
    if len(dataset) == 0:
        raise RuntimeError(f"{label}: no trainable molecules")
    pad_id = vocab["[PAD]"]
    loader = DataLoader(dataset, batch_size=batch_size, shuffle=True,
                        collate_fn=lambda b: _collate(b, pad_id))

    optimiser = torch.optim.AdamW(model.parameters(), lr=lr)
    model.train()
    history, step, started = [], 0, time.time()
    for epoch in range(epochs):
        losses = []
        for input_ids, attention, labels in loader:
            out = model(input_ids=input_ids, attention_mask=attention, labels=labels)
            out.loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimiser.step()
            optimiser.zero_grad()
            losses.append(float(out.loss))
            step += 1
            if max_steps and step >= max_steps:
                break
        history.append({"epoch": epoch + 1, "loss": round(float(np.mean(losses)), 4)})
        if verbose:
            print(f"    {label} epoch {epoch + 1}/{epochs}  loss {history[-1]['loss']:.4f}"
                  f"  ({(time.time() - started) / 60:.1f} min)", flush=True)
        if max_steps and step >= max_steps:
            break
    model.eval()
    return {"n_molecules": len(dataset), "n_skipped": dataset.skipped,
            "steps": step, "minutes": round((time.time() - started) / 60, 1),
            "history": history}


# --------------------------------------------------------------------------
# sampling
# --------------------------------------------------------------------------
@torch.no_grad()
def sample(model, vocab, inv_vocab, n: int, *, batch_size: int = 64,
           temperature: float = 1.0, top_p: float = 0.95,
           max_new_tokens: int = 120, verbose: bool = True) -> dict:
    """Sample molecules and decode them. Returns valid SMILES plus the counts.

    ``n_sampled`` is reported alongside the molecules because validity is a
    fraction of what was *attempted*, not of what survived.
    """
    model.eval()
    smiles, n_sampled, started = [], 0, time.time()
    while n_sampled < n:
        take = min(batch_size, n - n_sampled)
        prompt = torch.full((take, 1), vocab["[CLS]"], dtype=torch.long)
        out = model.generate(
            input_ids=prompt, attention_mask=torch.ones_like(prompt),
            max_new_tokens=max_new_tokens, do_sample=True,
            temperature=temperature, top_p=top_p,
            pad_token_id=vocab["[PAD]"], eos_token_id=vocab["[SEP]"])
        for row in out:
            selfies = decode_ids(row[1:], inv_vocab)
            if not selfies:
                continue
            from .chemutils import selfies_to_smiles
            smi = selfies_to_smiles(selfies)
            if smi:
                std = standardize_smiles(smi)
                if std:
                    smiles.append(std)
        n_sampled += take
        if verbose and n_sampled % (batch_size * 8) == 0:
            rate = (time.time() - started) / n_sampled
            print(f"      sampled {n_sampled}/{n}  valid {len(smiles)}  "
                  f"eta {rate * (n - n_sampled) / 60:.0f} min", flush=True)
    return {"smiles": smiles, "n_sampled": n_sampled,
            "minutes": round((time.time() - started) / 60, 1)}


# --------------------------------------------------------------------------
# the optimisation loop
# --------------------------------------------------------------------------
@dataclass
class OptimisationState:
    """Everything needed to resume, and everything the report needs."""
    rounds: list[dict] = field(default_factory=list)
    budget_spent: int = 0
    seen: set[str] = field(default_factory=set)

    def to_json(self) -> dict:
        return {"rounds": self.rounds, "budget_spent": self.budget_spent,
                "n_unique_seen": len(self.seen)}


def optimise(model, vocab, inv_vocab, artifact, *, budget: int, rounds: int,
             top_fraction: float = 0.2, round_epochs: int = 1,
             batch_size: int = 32, lr: float = 5e-5, sample_batch: int = 64,
             checkpoint_dir: Path | None = None, verbose: bool = True):
    """Hill-climb against the QSAR, checkpointing after every round.

    Checkpointing matters: this runs for hours unattended, and a crash in
    round 8 should cost one round, not the night.
    """
    import pandas as pd

    from . import features, qsar

    per_round = budget // rounds
    state = OptimisationState()
    all_rows = []
    scale = artifact.get("uncertainty_scale", 1.10)
    train_fps = features.fingerprints(artifact["train_smiles"])

    for r in range(1, rounds + 1):
        remaining = budget - state.budget_spent
        if remaining <= 0:
            break
        want = min(per_round, remaining)
        if verbose:
            print(f"\n  round {r}/{rounds}: sampling {want} "
                  f"(budget {state.budget_spent:,}/{budget:,})", flush=True)

        drawn = sample(model, vocab, inv_vocab, want, batch_size=sample_batch,
                       verbose=verbose)
        # Only molecules never scored before consume budget.
        fresh = [s for s in dict.fromkeys(drawn["smiles"]) if s not in state.seen]
        fresh = fresh[:remaining]
        state.seen.update(fresh)
        state.budget_spent += len(fresh)

        if not fresh:
            if verbose:
                print("    no new molecules this round; stopping early")
            break

        X = features.featurize(fresh)
        pred, std = qsar.predict_with_uncertainty(artifact["model"], X)
        sim = features.max_tanimoto_to(fresh, train_fps)
        rows = pd.DataFrame({"canonical_smiles": fresh, "pred_pIC50": pred,
                             "pred_sd": std * scale, "max_sim_to_train": sim,
                             "round": r})
        all_rows.append(rows)

        validity = len(drawn["smiles"]) / drawn["n_sampled"]
        summary = {
            "round": r, "n_sampled": drawn["n_sampled"],
            "n_valid": len(drawn["smiles"]), "validity": round(validity, 4),
            "n_new": len(fresh),
            "mean_pred": round(float(pred.mean()), 3),
            "max_pred": round(float(pred.max()), 3),
            "mean_sim_to_train": round(float(sim.mean()), 3),
            "sample_minutes": drawn["minutes"],
        }

        # Retrain on the best slice -- this is the optimisation pressure.
        keep_n = max(16, int(len(fresh) * top_fraction))
        keep = rows.nlargest(keep_n, "pred_pIC50")["canonical_smiles"].tolist()
        if r < rounds:
            ft = fine_tune(model, vocab, keep, epochs=round_epochs,
                           batch_size=batch_size, lr=lr,
                           label=f"round {r} retrain", verbose=verbose)
            summary["retrain"] = {"n_kept": len(keep), "steps": ft["steps"],
                                  "minutes": ft["minutes"],
                                  "final_loss": ft["history"][-1]["loss"]}
        state.rounds.append(summary)

        if verbose:
            print(f"    validity {100 * validity:.1f}% | mean pred "
                  f"{summary['mean_pred']:.2f} | max {summary['max_pred']:.2f} "
                  f"| sim-to-train {summary['mean_sim_to_train']:.3f}", flush=True)

        if checkpoint_dir:
            checkpoint_dir.mkdir(parents=True, exist_ok=True)
            pd.concat(all_rows, ignore_index=True).to_csv(
                checkpoint_dir / "generated_scored.csv", index=False)
            (checkpoint_dir / "state.json").write_text(
                json.dumps(state.to_json(), indent=2))
            model.save_pretrained(checkpoint_dir / "model")

    scored = pd.concat(all_rows, ignore_index=True) if all_rows else None
    return state, scored
