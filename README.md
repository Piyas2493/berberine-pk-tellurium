# berberine-pk-tellurium

A two-compartment oral pharmacokinetic (PK) model of berberine, written in Antimony, run with
Tellurium / libRoadRunner and exported to SBML. The repo also contains three computational PK
problems, each with an oracle (reference solution) and a validator that accepts correct answers
and rejects common mistakes.

This project sits next to my all-atom molecular dynamics work on berberine and a mammalian
plasma membrane. The MD work looks at how berberine meets the membrane at the molecular level.
This repo looks at the whole-body side: how much reaches the blood, how long it stays, and how
dosing changes exposure.

## Model

![single dose](figures/single_dose.png)

```
oral dose -> [gut depot] --ka--> [central, Vc] <--Q--> [peripheral, Vp]
                                       |
                                       CL
                                       v
                                  [eliminated]
```

| Parameter | Value | Meaning |
|---|---|---|
| F | 0.05 | Oral bioavailability |
| ka | 1.0 /h | Absorption rate constant |
| CL | 30 L/h | Clearance from the central compartment |
| Q | 20 L/h | Inter-compartmental clearance |
| Vc | 60 L | Central volume |
| Vp | 200 L | Peripheral volume |

**Note on parameters.** The values are illustrative. They capture the main known feature of
berberine (very low oral bioavailability) but they are not fitted to clinical data. Do not use
them for dosing decisions. Fitting them to published concentration-time data is the next step
(see Roadmap).

The model file is [`models/berberine_2cmt.ant`](models/berberine_2cmt.ant). The SBML version,
[`models/berberine_2cmt.xml`](models/berberine_2cmt.xml), is generated from it.

## Problems

Each problem is a self-contained script with a statement, an oracle and a validator. Every
oracle is computed two independent ways that must agree before it is trusted.

| # | File | Question | Answer | Traps the validator rejects |
|---|---|---|---|---|
| 01 | [`p01_trough.py`](problems/p01_trough.py) | Central concentration just before the 3rd dose of 500 mg q8h | 25.77 ug/L | Forgetting dose 1, one-compartment shortcut, mg/L vs ug/L |
| 02 | [`p02_auc_inf.py`](problems/p02_auc_inf.py) | AUC(0-inf) after one 500 mg dose | 0.833 mg*h/L | Stopping at 24 h, ignoring bioavailability |
| 03 | [`p03_saturable.py`](problems/p03_saturable.py) | AUC ratio, 1000 mg vs 500 mg, with Michaelis-Menten elimination | 2.845 | Assuming dose proportionality (2.0), too-short time window |

![repeated dosing](figures/repeated_dosing.png)
![linear vs saturable](figures/linear_vs_saturable.png)

## Run it

```bash
pip install -r requirements.txt
python problems/p01_trough.py      # prints the answer and which mistakes are rejected
python scripts/make_figures.py     # regenerates figures/ and the SBML file
python -m pytest -q                # 13 tests
```

Works in Google Colab too: upload the folder, then run `!pip install -r requirements.txt`.

## Tests

`tests/test_model_and_problems.py` checks that:

- mass is conserved (gut + central + peripheral + eliminated = F x dose at every time point)
- no amount ever goes negative
- the SBML export reproduces the Antimony model exactly
- every oracle passes its own validator
- every listed wrong answer is rejected

## Layout

```
models/     Antimony model and generated SBML
src/        pk_model.py: loading, dosing regimens, Cmax/Tmax, AUC, mass balance, SBML export
problems/   three problems, each with statement, oracle, validator and known wrong answers
tests/      pytest suite
scripts/    figure generation
figures/    generated plots
```

## Roadmap

- Fit F, ka, CL, Q, Vc and Vp to published berberine concentration-time data
- Add enterohepatic recirculation, which is reported for berberine
- Add a problem on multiple-dose accumulation to steady state
- Link membrane permeation estimates from the MD simulations to the absorption rate ka

## License

MIT
