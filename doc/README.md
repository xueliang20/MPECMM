# ecmodel_kit -- enzyme-constrained model (ecModel) construction toolkit

This toolkit merges the four-stage linear enzyme-constraint pipeline of
GECKO (SysBioChalmers/GECKO) with the cobra-based linear enzyme-constraint
implementation paradigm of ECMpy (tibbdc/ECMpy) into a single
enzyme-constrained model. 

## File list (6 Python + README)

| File | Responsibility | Corresponding capability |
|------|----------------|--------------------------|
| `ecmodel_config.py`  | Global config / ID naming conventions / unit conventions | Common foundation |
| `ecmodel_core.py`    | Model I/O (SBML/JSON/MATLAB); fault-tolerant MATLAB rebuild | Common foundation |
| `enzyme_data.py`     | Enzyme kinetics retrieval / cleaning / selection (local table + online + kcat prediction, three-level fallback) | GECKO retrieve+select |
| `ecmodel_build.py`   | Four-stage linear enzyme-constraint construction (draft -> functional -> proteome) | GECKO prepare + ECMpy ecModel |
| `ecmodel_simulate.py`| FBA / pFBA / protein bottleneck / kcat and protein-budget sensitivity scans | GECKO optimize + Stage5 |
| `run_pipeline.py`    | End-to-end pipeline (Stage0->5), dual CLI + function entry | Full-flow orchestration |

Dependencies: `cobra`, `pandas`, `scipy`, `numpy` (your `memote11` environment
already includes cobra).

## The math of the linear enzyme constraint (fully linear, solvable by
cobra/any LP solver)

For each reaction r catalyzed by protein p, introduce an enzyme concentration
pool metabolite `e_p`:
- Supply reaction `e_s_p : protein -> e_p` (provides that enzyme at steady state)
- Inject catalytic stoichiometry `e_p : -1/kcat_r` into metabolic reaction r

Running the reaction at v_r consumes `v_r / kcat_r` moles of enzyme; enzyme-pool
steady state automatically gives:

    sum_r v_r / kcat_r <= E_max_p     <=>     v_r <= kcat_r * E_r   (enzyme-quantity constraint)

Global protein budget (Stage 4): the supply reaction is changed to consume the
protein pool `protein` by MW, and a reaction `protein_pool : -> protein` with
upper bound `P_total` is added:

    sum_p (enzyme moles consumed * MW_p) <= P_total

Together these give the complete enzyme-constraint + total-protein-constraint,
fully linear throughout.

## GECKO four-stage mapping

- Stage 0/1 empty       : input GEM (with GPRs), loaded by `ecmodel_core.load_model`
- Stage 1/2 draft       : `build_draft_ecmodel` builds enzyme pools + supply reactions + injects -1/kcat
- Stage 3   functional  : `functionalize` fills gaps by per-gene median + growth validation
- Stage 4   proteome    : `apply_proteome_constraint` adds the total protein budget

## Quick start

```bash
python run_pipeline.py --model eciCG875.xml \
    --kinetics kinetics.tsv --total-protein 0.38 \
    --output ecmodel_out.xml --report report.json
```

```python
from run_pipeline import run
res = run(model='eciCG875.xml', kinetics='kinetics.tsv',
          total_protein=0.38, output='ecmodel_out.xml')
print(res['before']['growth'], '->', res['after']['growth'])
```

## kinetics.tsv data-table column format

| Column | Meaning | Unit | Required |
|--------|---------|------|----------|
| gene_id | gene/protein ID (aligned with the model's GPRs) | - | yes |
| reaction | reaction ID | - | recommended (imputed by per-gene median if missing) |
| kcat | turnover number | s^-1 (default, *3600) or h^-1 | yes |
| mw | protein molecular weight | g/mmol | recommended (uses 50000 if missing) |
| abundance | protein abundance | mmol/gDW | optional (as enzyme-supply cap) |

## Online retrieval / kcat prediction hooks (optional)

Write a py file exposing a function and inject it via `--retriever my.py:fetch`:

```python
# my.py
def fetch(gene, reaction):
    # return (kcat, source) or None; kcat unit matches the original (s^-1)
    from enzyme_data import KineticRecord
    return KineticRecord(gene=gene, reaction=reaction, kcat=5.0, source='brenda')
```

`--predictor` works the same way; the function signature is
`predict(gene, reaction) -> float`.

