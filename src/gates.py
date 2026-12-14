"""Validation gates for the generative arm.

The first attempt at this project produced confident, wrong numbers because
nothing checked the model was wired up correctly. The tokenizer is WordPiece
*over* SELFIES tokens, so an unrecognised token such as ``[Branch1]`` is not
reported as unknown and does not raise — it is silently shredded into
subword fragments (``[Bran`` + ``##ch`` + ``##1]``). The pipeline then runs
to completion on a model whose pretrained chemistry has been destroyed.

Four gates make that failure impossible to miss. A gate failure stops the
pipeline; it is never worked around.

1. ``vocabulary_gate``  — every SELFIES token must exist in the model vocabulary
2. ``roundtrip_gate``   — SMILES -> SELFIES -> SMILES must be lossless
3. ``validity_gate``    — samples must decode to real molecules
4. ``novelty_gate``     — novelty must be below 100% after fine-tuning

Gate 3 run on the *pretrained* model, before any fine-tuning, is the cheap
check that would have caught the original bug in five minutes.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Sequence

from .chemutils import (
    selfies_to_smiles,
    smiles_to_selfies,
    split_selfies,
)


class GateFailure(AssertionError):
    """Raised when a validation gate does not pass."""


@dataclass
class GateReport:
    name: str
    passed: bool
    summary: str
    details: dict = field(default_factory=dict)

    def __str__(self) -> str:
        mark = "PASS" if self.passed else "FAIL"
        return f"[{mark}] {self.name}: {self.summary}"

    def raise_if_failed(self) -> "GateReport":
        if not self.passed:
            raise GateFailure(str(self))
        return self


def vocabulary_gate(
    selfies_list: Iterable[str],
    vocab: set[str],
    *,
    max_examples: int = 15,
) -> GateReport:
    """Every SELFIES token must already exist in the model's vocabulary.

    Never satisfy this gate by calling ``resize_token_embeddings``. Adding a
    token gives it a random vector; for grammar tokens such as ``[Branch1_1]``
    that discards the pretrained model's knowledge of molecular structure.
    """
    counts: dict[str, int] = {}
    n = 0
    for s in selfies_list:
        n += 1
        for token in split_selfies(s):
            if token not in vocab:
                counts[token] = counts.get(token, 0) + 1

    worst = sorted(counts.items(), key=lambda kv: -kv[1])[:max_examples]
    passed = not counts
    summary = (
        f"{n} molecules, 0 unknown tokens"
        if passed
        else (
            f"{len(counts)} unknown token types over {sum(counts.values())} "
            f"occurrences in {n} molecules; worst: {[t for t, _ in worst]}"
        )
    )
    return GateReport(
        "vocabulary",
        passed,
        summary,
        {"n_molecules": n, "unknown_types": len(counts),
         "unknown_occurrences": sum(counts.values()), "worst": dict(worst)},
    )


def roundtrip_gate(
    smiles_list: Sequence[str],
    *,
    min_fraction: float = 0.99,
) -> GateReport:
    """SMILES -> SELFIES -> SMILES must return the identical canonical string."""
    ok = 0
    failures: list[str] = []
    for smi in smiles_list:
        selfies = smiles_to_selfies(smi)
        back = selfies_to_smiles(selfies) if selfies else None
        if back is not None and back == smi:
            ok += 1
        elif len(failures) < 10:
            failures.append(smi)

    n = len(smiles_list)
    frac = ok / n if n else 0.0
    passed = frac >= min_fraction
    return GateReport(
        "roundtrip",
        passed,
        f"{ok}/{n} = {100 * frac:.2f}% lossless (need >= {100 * min_fraction:.0f}%)",
        {"n": n, "ok": ok, "fraction": frac, "examples": failures},
    )


def validity_gate(
    smiles_list: Sequence[str | None],
    n_sampled: int,
    *,
    min_fraction: float = 0.70,
    label: str = "validity",
) -> GateReport:
    """Decoded samples must be real molecules at a reasonable rate.

    Run against the **pretrained** model before fine-tuning, this detects a
    broken tokenizer wiring immediately. Measured on ChemGPT-19M with the
    correct ``selfies==1.0.4`` alphabet: 99.5%.
    """
    valid = [s for s in smiles_list if s]
    frac = len(valid) / n_sampled if n_sampled else 0.0
    unique = len(set(valid))
    passed = frac >= min_fraction
    return GateReport(
        label,
        passed,
        f"{len(valid)}/{n_sampled} = {100 * frac:.1f}% valid "
        f"(need >= {100 * min_fraction:.0f}%), {unique} unique",
        {"n_sampled": n_sampled, "n_valid": len(valid),
         "fraction": frac, "n_unique": unique},
    )


def distribution_shift_gate(
    pretrained_smiles: Sequence[str],
    finetuned_smiles: Sequence[str],
    training_smiles: Sequence[str],
    *,
    min_delta: float = 0.03,
    alpha: float = 0.01,
) -> GateReport:
    """Fine-tuning must measurably move the output toward the training set.

    This replaces ``novelty_gate`` as the hard check that fine-tuning took
    effect, because novelty tests that claim badly. Requiring a model to
    reproduce, exactly, at least one of 706 training molecules within 500
    samples is not a reliable signal: chemical space is vast and a perfectly
    well-fine-tuned model can legitimately return 100% novel draws. The smoke
    run failed that gate after two training steps, which is correct, but the
    full run could fail it while working perfectly, which is not.

    What we actually care about is whether the output *distribution* moved.
    So measure it directly: nearest-neighbour Tanimoto to the fine-tuning set,
    for samples drawn before fine-tuning and after. A model that learned the
    distribution produces molecules measurably more similar to it. This is a
    stricter test than novelty, not a looser one -- it cannot be satisfied by
    a single lucky duplicate, and it fails loudly if fine-tuning did nothing.

    Novelty is still computed and reported; it is a diagnostic, not a gate.
    """
    from scipy.stats import mannwhitneyu

    from .features import fingerprints, max_tanimoto_to

    train_fps = fingerprints(list(training_smiles))
    sim_pre = max_tanimoto_to(list(pretrained_smiles), train_fps)
    sim_post = max_tanimoto_to(list(finetuned_smiles), train_fps)
    mean_pre, mean_post = float(sim_pre.mean()), float(sim_post.mean())
    delta = mean_post - mean_pre

    try:
        pvalue = float(mannwhitneyu(sim_post, sim_pre, alternative="greater").pvalue)
    except ValueError:
        pvalue = 1.0

    passed = delta >= min_delta and pvalue < alpha
    return GateReport(
        "distribution-shift",
        passed,
        f"mean Tanimoto to fine-tuning set {mean_pre:.3f} -> {mean_post:.3f} "
        f"(delta {delta:+.3f}, need >= {min_delta}; Mann-Whitney p={pvalue:.2e}, "
        f"need < {alpha})",
        {"mean_pretrained": round(mean_pre, 4), "mean_finetuned": round(mean_post, 4),
         "delta": round(delta, 4), "p_value": pvalue,
         "n_pretrained": len(sim_pre), "n_finetuned": len(sim_post)},
    )


def novelty_gate(
    generated: Iterable[str],
    training_smiles: set[str],
    *,
    max_fraction: float = 0.999,
) -> GateReport:
    """Fraction of samples that are not literally in the training set.

    **Reported as a diagnostic, not enforced as a gate.** See
    ``distribution_shift_gate`` for why: exact reproduction is a noisy proxy
    for "did fine-tuning work", and a correct model can score 100% novel.
    The first attempt reported 100.00% novelty and read it as success -- but
    what was actually wrong there was the chemistry, which the validity and
    distribution-shift gates catch directly.
    """
    gen = list(generated)
    novel = [s for s in gen if s not in training_smiles]
    frac = len(novel) / len(gen) if gen else 0.0
    passed = frac <= max_fraction
    return GateReport(
        "novelty",
        passed,
        f"{len(novel)}/{len(gen)} = {100 * frac:.2f}% novel "
        f"(need <= {100 * max_fraction:.1f}%; 100% means the fine-tune failed)",
        {"n": len(gen), "n_novel": len(novel), "fraction": frac},
    )


def run_gates(reports: Sequence[GateReport], *, strict: bool = True) -> list[GateReport]:
    """Print every gate, then raise on the first failure if ``strict``."""
    for report in reports:
        print(report)
    if strict:
        for report in reports:
            report.raise_if_failed()
    return list(reports)
