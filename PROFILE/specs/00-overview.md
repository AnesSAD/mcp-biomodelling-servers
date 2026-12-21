# 00 — Overview and glossary

Status: Accepted (2026-12-09); glossary extended 2026-12-21 with spec 12's terms
(no decision of this spec changed)

## Purpose

Defines what the PROFILE server is for, the vocabulary used by every other
spec, the V1 scope, and where the server sits in the suite.

## Background

The original PROFILE pipeline has two independent steps:

1. **Profile generation** (R Markdown, `Scripts/Profiles/*.Rmd`). It turns raw
   cohort data (mutations, copy-number alterations, RNA, proteins downloaded
   from cBioPortal: METABRIC, TCGA) into per-patient tables expressed on the
   model's nodes. Output: `Results/Profiles/*.csv`.
2. **Personalization and simulation** (Python,
   `Scripts/Simulations/MaBoSS_specific.py`). For each patient, it copies the
   model's `.bnd`/`.cfg`, edits them according to the patient's profile, runs
   MaBoSS, and keeps the final probability of each output node. Output: one
   line per patient in `Results/Simulations/*.txt`.

The 2018 paper uses the results to stratify patients, for example by
correlating simulated Proliferation with survival. Later work (Béal 2021,
Montagud 2022) uses the same personalized models to look for patient-specific
treatments: inhibitions that move a patient's model towards a desired fate,
such as more Apoptosis or less Proliferation.

## Glossary

| Term | Meaning in these specs |
|---|---|
| **Generic model** | A Boolean model built from literature knowledge that describes the mechanisms of a disease, not of one patient. All patients share it. The original README also uses "generic" for a model that is not tissue-specific (Fumia 2013, pan-cancer) as opposed to a tissue-specific one (Zanudo 2017, breast). Here, "generic" means **not patient-specific** unless stated otherwise. |
| **Node** | A variable of the Boolean model, usually a gene, a protein, a complex, or a phenotype. |
| **Input node** | A node whose rule is itself (`logic = X;`). It represents an external signal, such as a growth factor. |
| **Constant node** | A node whose rule is `0` or `1`. |
| **Output node** | A node whose final probability is reported, typically a phenotype such as Apoptosis or Proliferation. In MaBoSS terms, an *external* node (`is_internal = 0`). |
| **Profile** | A table with one row per patient and one column per node. Each value says what the patient's data tell us about that node: binary 0/1, continuous [0,1], or NA (no information). |
| **Profile kind** | How a profile is applied to the model: `mutants`, `init_cond`, `rates_basic`, `rates_advanced` (spec 03). |
| **Personalization** | Applying one patient's profile(s) to the generic model, which gives a **patient-specific model**. |
| **Cohort** | The set of patients personalized and simulated together. |
| **WT run** | Simulation of the unmodified generic model, used as a reference. |
| **Treatment** | A simulated perturbation of one or more nodes (inhibition or activation, full or partial) applied to a patient-specific model (spec 06). |
| **Interpretation rule** | A condition on raw variants plus the value it sets, used to turn omics data into profile values (spec 12). Distinct from a *logical rule*, which is the model's own logic and is never edited by this server. |
| **Call** | One 0/1 value an interpretation rule produces for one patient and one gene, before aggregation to a model node (spec 12). |
| **Tier 1 / Tier 2** | Tier 1 calls are what a curated source (OncoKB) asserts: read-only, and they win conflicts. Tier 2 calls come from the user's own rules and only fill Tier 1's blanks (spec 12). |
| **Workspace** | The local folder holding interpretation rules, input checksums and run history, so that work survives a session (spec 12). |
| **Workbench** | The local interactive window onto a workspace (spec 12). |

## Workflow

```
 Generic model (.bnd/.cfg)          Profiles (CSV, one or several kinds)
 from a file, inline text,          produced outside the server in V1
 or a MaBoSS handoff                (spec 11 = future in-server generation)
          │                                       │
          └──────────────┬────────────────────────┘
                         ▼
             Validate model ⟷ profiles (spec 01, 02)
                         ▼
             Personalize each patient (spec 03)
                         ▼
             Simulate the cohort + WT run (spec 04)
                         ▼
     Cohort table: patient × output probabilities (spec 05)
                         ▼
     Treatment screening per patient / cohort (spec 06)
                         ▼
     Export a patient-specific model → MaBoSS / PhysiCell (spec 08)
```

## Position in the suite

```
NeKo ──► MaBoSS ──► PROFILE ──► PhysiCell
(network)  (generic     (patient-specific
            Boolean      models, cohort)
            model)
```

PROFILE does not build or edit model logic. Rule editing stays in MaBoSS.
PROFILE only changes initial states, rates, and which nodes are outputs.

## V1 scope

In scope:
- Loading a generic MaBoSS model and one or more profile CSVs.
- The four personalization methods of the original script.
- Cohort simulation with a WT reference, durable results, and bounded
  retrieval.
- Treatment screening on personalized models.
- Exporting a patient-specific model.

Out of scope for V1 (see spec 11):
- Generating profiles from raw omics data.
- Downloading data from cBioPortal, TCGA, or any other database.
- Survival analysis or other clinical statistics beyond simple group
  comparisons.

## Decisions

1. **Server name and identity.** **Decided (2026-12-09):** server `PROFILE`,
   plugin `profile`, command `mcp-profile-server`, folder `PROFILE/`.
2. **Purpose statement.** **Decided (2026-12-09):** both. V1 supports cohort
   stratification (2018 paper) and treatment screening (2021/2022 papers);
   treatment screening is a separate stage after personalization and cohort
   simulation (spec 06).
3. **Model generality.** **Decided (2026-12-09):** any MaBoSS model. Nodes
   without `$u_X`/`$d_X` parameters are reported with a clear "cannot be
   personalized by rates or mutants" diagnostic; they can still receive
   initial conditions (spec 03).

## Out of scope

Implementation details, tool names, and file layout: see specs 07 and 09.
