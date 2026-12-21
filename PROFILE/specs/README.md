# PROFILE server — specifications

These documents specify a fifth MCP server for this suite, **PROFILE**. It
personalizes a generic MaBoSS Boolean model with per-patient omics profiles,
simulates the resulting cohort of patient-specific models, and compares
simulated phenotypes and candidate treatments across patients.

The server ports the simulation half of
[sysbio-curie/PROFILE](https://github.com/sysbio-curie/PROFILE). The reference
for every statement about the original code is commit
[`87db279`](https://github.com/sysbio-curie/PROFILE/tree/87db279aa064efd5c923560f0aefac653a79a9e6)
(2025-12-02).

No code is written until the specs below are accepted.

**Current scope (2026-12-10):** generic model file → MaBoSS → PROFILE. PhysiCell
work is paused: the `profile-to-physicell` handoff of spec 08 exists but gets no
further development, and was only tested against a stub configuration.

## Index

| # | Spec | Status |
|---|---|---|
| 00 | [Overview and glossary](00-overview.md) | Accepted |
| 01 | [Model input](01-model-input.md) | Accepted |
| 02 | [Profile data](02-profile-data.md) | Accepted |
| 03 | [Personalization methods](03-personalization-methods.md) | Accepted |
| 04 | [Cohort simulation](04-cohort-simulation.md) | Accepted |
| 05 | [Results and analysis](05-results-and-analysis.md) | Accepted |
| 06 | [Treatment screening](06-treatment-screening.md) | Accepted |
| 07 | [MCP tools](07-mcp-tools.md) | Accepted |
| 08 | [Handoffs](08-handoffs.md) | Accepted |
| 09 | [Packaging and integration](09-packaging-and-integration.md) | Accepted |
| 10 | [Validation and tests](10-validation-and-tests.md) | Accepted |
| 11 | [Profile generation](11-profile-generation.md) | Mutations and CNA done; RNA done; proteins future |
| 12 | [Interpretation rules and the workbench](12-interactive-tool.md) | Accepted; not implemented |

## Spec format

Every spec has the same sections:

- **Purpose**: what the spec decides.
- **Background**: what the original PROFILE does, with file and line
  references to the reference commit.
- **Proposal**: what this server will do.
- **Decisions to make**: numbered questions, each with options and a
  recommended default. A spec is accepted once each decision has an answer.
- **Out of scope**.

## Review process

1. Review the specs in order, 00 → 11, one at a time.
2. Settle each "Decisions to make" item. The spec is updated, each decision is
   recorded as **Decided: …**, and the status becomes `Accepted`.
3. When a decision changes an earlier spec, that spec goes back to `In review`.
   Spec 07 depends on 01–06, spec 09 on 07–08, and spec 10 on all of them.
4. Once 00–10 are accepted, a separate development plan is written. Specs 11
   and 12 describe work after V1 and do not block development; spec 12 builds on
   spec 11's `build_mutant_profile` without changing it.

## References

- Béal J, Montagud A, Traynard P, Barillot E, Calzone L. *Personalization of
  Logical Models With Multi-Omics Data Allows Clinical Stratification of
  Patients.* Front. Physiol. 2019;9:1965. doi:10.3389/fphys.2018.01965
- Béal J, Pantolini L, Noël V, Barillot E, Calzone L. *Personalized logical
  models to investigate cancer response to BRAF treatments in melanomas and
  colorectal cancers.* PLoS Comput Biol. 2021;17(1):e1007900.
- Montagud A, Béal J, Tobalina L, et al. *Patient-specific Boolean models of
  signalling networks guide personalised treatments.* eLife. 2022;11:e72626.
- Original repository license: BSD 3-Clause, © 2018 Computational Systems
  Biology of Cancer at Institut Curie.
