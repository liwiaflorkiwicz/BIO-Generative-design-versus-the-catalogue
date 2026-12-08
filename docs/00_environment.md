# Stage 00 — Environment, and the SELFIES alphabet investigation

Date: 8 Dec 2026. Machine: AMD Ryzen 7 5700U, 8 cores, 15.3 GB RAM, no CUDA.

## Why the first generative run failed

The earlier notebook (`chemgpt-generation` branch) fine-tuned
`ncfrey/ChemGPT-4.7M` and reported:

| metric | value | how it was read | what it meant |
|---|---|---|---|
| validity | 94.6% | success | SELFIES decodes almost anything; uninformative |
| novelty | **100.00%** | success | the model never learned the training set |
| passed med-chem filters | 104 / 8606 = **1.2%** | "strict filters" | the output was chemically implausible |
| mean predicted pIC50 | 5.76 ± 0.36 | — | the generator found nothing the QSAR liked |

The notebook also printed, without alarm:

```
Adding 28 unseen SELFIES tokens to tokenizer:
['[#Branch1]', '[#Branch2]', '[=Branch1]', '[=Branch2]', '[Branch1]',
 '[Branch2]', '[=Ring1]', '[=Ring2]', '[NH1]', '[N+1]', '[O-1]', '[Si]',
 '[C@@H1]', '[C@H1]', '[C@]', '[C@@]', '[2H]', '[/C]', '[\\C]', ...]
```

`[Branch1]` and `[Ring1]` are not exotic chemistry — they are the core
*grammar* of SELFIES. A chemical language model that has never seen them
cannot be said to understand molecules at all.

## Root cause

ChemGPT's vocabulary (684 tokens, downloaded from the model repository) uses
the **SELFIES v1.0 alphabet**:

```
[Branch1_1] [Branch1_2] [Branch1_3] [Branch2_1] ... [Branch3_3]
[Ring1] [Ring2] [Ring3] [Expl=Ring1] [Expl=Ring2]
[O-expl] [NHexpl] [N+expl] [Siexpl] [CHexpl]
```

`selfies` 2.x renamed all of them — `[Branch1]`, `[=Ring1]`, `[O-1]`,
`[NH1]`, `[Si]`. Same concepts, different spelling. The notebook used 2.x.

Two further facts about the vocabulary, found by searching it directly:

- it contains **no `@` tokens at all** — no stereochemistry, anywhere;
- it contains no `[2H]` and no directional bonds (`[/C]`, `[\C]`).

ChemGPT's PubChem10M pretraining corpus was evidently flattened before
training.

### Why nothing crashed

The tokenizer is **WordPiece over SELFIES tokens** — note the `##ch`, `##1_`,
`##expl]` entries in the vocabulary. An unrecognised token does not become
`[UNK]` and does not raise; it is split into subword fragments
(`[Bran` + `##ch` + `##1]`). On top of that, the notebook called
`model.resize_token_embeddings()`, which handed each "new" grammar token a
random vector. The pretrained chemistry was discarded and the pipeline ran
happily to completion, producing confident, wrong numbers.

## Measurements

500 CDK2 molecules from `data/raw/CDK2_chembl.csv`, encoded and checked
token-by-token against the real 684-token vocabulary:

| `selfies` | stereochemistry | unknown token types | occurrences | round-trip |
|---|---|---|---|---|
| 2.1.x | kept | 26 | 4701 | 100% |
| 2.1.x | stripped | 13 | 4387 | 100% |
| 1.0.x | kept | 13 | 317 | 100% |
| **1.0.4** | **stripped** | **0** | **0** | **100%** |

**Both halves of the fix are required.** The v1 alphabet alone still leaves 13
unknown token types (chirality `[C@Hexpl]`, directional bonds `[/C]`, `[\C]`);
stripping stereochemistry alone does nothing for 2.x.

Gotcha: `selfies.__version__` reports `1.0.3` for the 1.0.4 release. Pin and
verify by package metadata, not that attribute.

## Pretrained-model gate

With the fix applied, sampling `ncfrey/ChemGPT-19M` **before any fine-tuning**:

```
sampled 200 in 42s   (212 ms/mol, est. 10,000 in ~35 min)
valid            199/200 = 99.5%
unique of valid  199/199 = 100.0%
heavy atoms      median 23, range 9-83

CCc1ccc(OCCCO)nc1Nc1ccccc1F
CCc1ccccc1CCNNCCC1=C(C=CN)C(CN)=NC1
CCCCCc1ccccc1NC(=O)CC1=C(C=CC=CC=COCC)CCC(=C(C)CC(=O)Nc2ccccc2C)OCC1
```

Recognisable drug-like chemistry. The pretrained prior is intact, and this
check costs under a minute — it would have caught the original bug
immediately.

## Model choice

| | ChemGPT-4.7M | **ChemGPT-19M** | ChemGPT-1.2B |
|---|---|---|---|
| layers / heads | 24 / 16 | 24 / 16 | 24 / 16 |
| hidden size | 128 | **256** | 2048 |
| vocabulary | 684 | **684** | 684 |
| CPU viable here | yes | **yes** | no |

All three share the identical vocabulary, so the fix transfers unchanged.
**19M is the production model**; 4.7M is the smoke-test profile for validating
the pipeline end to end in minutes before an overnight run. The 1.2B is
roughly 60x the 19M per token and is not CPU-viable.

## Consequences for the project

1. `selfies==1.0.4` is pinned in `environment.yml` and enforced by
   `tests/test_selfies_gate.py`.
2. `src/chemutils.standardize_smiles` strips stereochemistry **by default**.
3. **Stereochemistry is lost.** This is a genuine limitation — kinase binding
   is stereospecific — forced by the pretrained model rather than chosen. It
   must be stated in the report, and it means the generative arm cannot
   propose a specific enantiomer.
4. `model.resize_token_embeddings()` is never called. `src/gates.py` asserts
   zero unknown tokens instead.

## Reproducing

```bash
conda env create -f environment.yml
conda activate bioinf-cdk2
pytest -q                    # 4 passed
```
