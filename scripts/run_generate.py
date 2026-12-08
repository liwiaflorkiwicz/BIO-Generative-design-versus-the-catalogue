"""Stage 04: the generative arm -- fine-tune ChemGPT, then optimise it.

    python scripts/run_generate.py            # the real run (hours)
    python scripts/run_generate.py --smoke    # ChemGPT-4.7M, tiny budget

ARM B. Spends exactly the same budget of QSAR scoring calls as the catalogue
arm and is judged by the same rules in src/selection.py.
"""
import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import joblib
import pandas as pd
import torch

from src import config, gates, generator, selection
from src.chemutils import smiles_to_selfies

ACTIVE_THRESHOLD = 7.0      # pIC50; 706 of the 1767 curated compounds


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true",
                    help="tiny end-to-end run on the 4.7M model")
    args = ap.parse_args()
    config.ensure_dirs()
    started = time.time()

    if args.smoke:
        model_name, budget, rounds, epochs = config.GENERATOR_MODEL_SMOKE, 300, 2, 1
        out_tag, n_gate = "smoke", 100
    else:
        model_name, budget, rounds, epochs = config.GENERATOR_MODEL, config.SCORING_BUDGET, 10, 10
        out_tag, n_gate = "generative", 500

    print(f"=== Stage 04: {model_name} | budget {budget:,} | {rounds} rounds ===")
    artifact = joblib.load(config.MODELS / f"{config.TARGET_NAME}_qsar.joblib")
    train_smiles = set(artifact["train_smiles"])

    df = pd.read_csv(config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv")
    actives = df[df["pIC50"] >= ACTIVE_THRESHOLD]["canonical_smiles"].tolist()
    if args.smoke:
        actives = actives[:64]
    print(f"fine-tuning set: {len(actives)} actives with pIC50 >= {ACTIVE_THRESHOLD}")

    model, tokenizer, vocab = generator.load_generator(model_name)
    inv_vocab = {i: t for t, i in vocab.items()}

    # ---- gates 1 and 2: before touching the model ------------------------
    print("\n--- gates (pre-training) ---")
    selfies_list = [s for s in (smiles_to_selfies(x) for x in actives) if s]
    reports = [
        gates.vocabulary_gate(selfies_list, set(vocab)),
        gates.roundtrip_gate(actives),
    ]
    for r in reports:
        print(f"  {r}")
    gates.run_gates(reports, strict=True)

    # ---- gate 3: the pretrained model must already make molecules --------
    print(f"\n--- gate 3: sampling {n_gate} from the PRETRAINED model ---")
    pre = generator.sample(model, vocab, inv_vocab, n_gate, verbose=False)
    g3 = gates.validity_gate(pre["smiles"], pre["n_sampled"],
                             label="pretrained-validity")
    print(f"  {g3}  ({pre['minutes']:.1f} min)")
    g3.raise_if_failed()

    # ---- fine-tune -------------------------------------------------------
    print(f"\n--- fine-tuning on {len(actives)} actives, {epochs} epochs ---")
    ft = generator.fine_tune(model, vocab, actives, epochs=epochs,
                             label="fine-tune")
    ft_dir = config.MODELS / f"chemgpt_finetuned_{out_tag}"
    model.save_pretrained(ft_dir)
    tokenizer.save_pretrained(ft_dir)
    print(f"  saved {ft_dir} ({ft['minutes']:.1f} min, {ft['steps']} steps)")

    # ---- gate 4: fine-tuning must have measurably taken effect -----------
    print(f"\n--- gate 4: did fine-tuning move the distribution? ---")
    post = generator.sample(model, vocab, inv_vocab, n_gate, verbose=False)
    g_valid = gates.validity_gate(post["smiles"], post["n_sampled"],
                                  label="finetuned-validity")
    g_shift = gates.distribution_shift_gate(pre["smiles"], post["smiles"], actives)
    g_novel = gates.novelty_gate(post["smiles"], train_smiles)   # diagnostic only
    print(f"  {g_valid}\n  {g_shift}\n  {g_novel}  [diagnostic, not enforced]")
    gates.run_gates([g_valid, g_shift], strict=True)

    # ---- optimise against the QSAR ---------------------------------------
    print(f"\n--- optimising against the QSAR ({rounds} rounds) ---")
    ckpt = config.MODELS / f"chemgpt_optimised_{out_tag}"
    state, scored = generator.optimise(
        model, vocab, inv_vocab, artifact, budget=budget, rounds=rounds,
        sample_batch=128, checkpoint_dir=ckpt)
    if scored is None:
        raise SystemExit("optimisation produced no molecules")

    # ---- shared selection rules ------------------------------------------
    print("\n--- scoring ARM B through the shared selection rules ---")
    result = selection.score_library(
        scored["canonical_smiles"].tolist(), artifact, name="generative",
        budget=budget, top_k=config.TOP_K, train_smiles=train_smiles)

    # Round 1 came from the model before any optimisation pressure: the
    # fine-tuned-only control, free of charge.
    control = scored[scored["round"] == 1]["canonical_smiles"].tolist()
    ctrl = selection.score_library(control, artifact, name="finetuned_only",
                                   budget=budget, top_k=config.TOP_K,
                                   train_smiles=train_smiles, verbose=False)

    out = config.DATA_PROCESSED
    suffix = "_smoke" if args.smoke else ""
    scored.to_csv(out / f"arm_generative_rounds{suffix}.csv", index=False)
    result.scored.to_csv(out / f"arm_generative_scored{suffix}.csv", index=False)
    result.top_k.to_csv(out / f"arm_generative_top50{suffix}.csv")
    ctrl.top_k.to_csv(out / f"arm_finetuned_only_top50{suffix}.csv")

    top = result.top_k
    report = {
        "arm": "generative", "model": model_name, "smoke": args.smoke,
        "active_threshold": ACTIVE_THRESHOLD, "n_finetune_molecules": len(actives),
        "gates": [{"name": r.name, "passed": r.passed, "summary": r.summary,
                   "details": r.details}
                  for r in (*reports, g3, g_valid, g_shift, g_novel)],
        "fine_tune": ft,
        "optimisation": state.to_json(),
        "budget": budget, "budget_spent": result.budget_spent,
        "passed_medchem": result.n_passing_medchem,
        "top_k_stats": {
            "mean_pred_pIC50": round(float(top["pred_pIC50"].mean()), 3),
            "max_pred_pIC50": round(float(top["pred_pIC50"].max()), 3),
            "mean_QED": round(float(top["QED"].mean()), 3),
            "mean_SA": round(float(top["SA"].mean()), 3),
            "mean_max_sim_to_train": round(float(top["max_sim_to_train"].mean()), 3),
            "fraction_in_domain": round(float(top["in_domain"].mean()), 3),
            "distinct_scaffolds": int(top["scaffold"].nunique()),
        },
        "control_finetuned_only": {
            "n_molecules": len(control),
            "mean_pred_pIC50": round(float(ctrl.top_k["pred_pIC50"].mean()), 3),
            "mean_max_sim_to_train": round(float(ctrl.top_k["max_sim_to_train"].mean()), 3),
        },
        "total_minutes": round((time.time() - started) / 60, 1),
    }
    path = config.RESULTS / f"04_generative_report{suffix}.json"
    path.write_text(json.dumps(report, indent=2))

    print(f"\n=== done in {report['total_minutes']:.0f} min ===")
    print(f"  mean predicted pIC50 (top {len(top)}): {top['pred_pIC50'].mean():.2f}")
    print(f"  mean similarity to training set:  {top['max_sim_to_train'].mean():.3f}")
    print(f"  fraction inside applicability domain: {top['in_domain'].mean():.2f}")
    print(f"  distinct scaffolds: {top['scaffold'].nunique()}/{len(top)}")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
