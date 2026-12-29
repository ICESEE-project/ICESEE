# ICESEE user manual

[Download the illustrated manual](ICESEE-user-manual.pdf) · [Build the PDF](../../scripts/docs/manual/README.md)

Start with the [Lorenz tutorial](student-tutorial.md) to run a complete forecast and analysis. For an ice-sheet case, choose the model and execution mode below, then record the source revision, input data, and environment alongside the results.

The core chapters describe the published `features_debug` commit `3748e416d3a8120cc860119bd7224c6f9ad41ff7`, inspected on 10 November 2026. A branch name can move. Record the full commit and any local diff. The repository package metadata declares version `0.1.9`; the earlier paper and archive use `v1.0.0`. These identifiers have not been reconciled into a new release. Use the commit as the unambiguous identifier until maintainers resolve release metadata. The handbook is documentation of an inspected implementation, not certification of every model/configuration combination. Later [ISSM corrections](https://github.com/ICESEE-project/ICESEE/pull/74) identified during the compact runs fix missing-result propagation, directory restoration and initial/terminal reference output; retain the exact published source and sample record when using them.

The December 2026 [Pine Island forecast chapter](pine-island-forecasts.md)
covers later Mode 3 experiments with EnKF, LETKF and an ensemble advanced
without observations. It gives instructions for checking the archived results
and for running a matched comparison. The chapter identifies its own source
revisions. The code and configuration indexes reflect the current checkout.

## Reading routes

| Reader and immediate task | Read in this order |
|---|---|
| New student running a first case | [Student tutorial](student-tutorial.md), [sample runs](sample-runs.md), [configuration](configuration.md), [operations](operations.md) |
| Understand the four execution modes | [Parallelization modes](parallelization-modes.md), [architecture](architecture.md), [numerics](numerics.md) |
| Understand inversion and parameter inference | [Inversion and inference](inversion-and-inference.md), [current developments](current-developments.md), [ISSM coupling](coupling-issm.md) |
| Read the scientific background | [Annotated literature](literature.md), [numerics](numerics.md) |
| Student submitting an ice-sheet calculation | [Deployment](deployment.md), the example README, [operations](operations.md), [numerics](numerics.md) |
| Developer diagnosing a hang or unexpected state | [Architecture](architecture.md), [testing](testing-and-contributing.md), [module and API index](api-reference.md) |
| Compare EnKF and LETKF with a forecast without updates | [Pine Island forecasts](pine-island-forecasts.md), [observation coverage](observation-coverage.md) |
| Couple Icepack or ISSM | [Icepack coupling](coupling-icepack.md), [ISSM coupling](coupling-issm.md), [mode-by-mode execution](parallelization-modes.md) |
| Bring a new application on board | [Application onboarding](application-onboarding.md), [copyable templates](templates/README.md), [model integration](model-integration.md) |
| Developer integrating another model | [Model integration](model-integration.md), [state ownership](architecture.md#state-ownership), [configuration](configuration.md) |
| Researcher interpreting the updated developments | [Current developments](current-developments.md), [numerics](numerics.md), [architecture](architecture.md), the technical-report manuscript and its evidence registry |
| Local team deciding whether a case can proceed | [Validation record and production checklist](production-readiness.md), [operations](operations.md), the selected application's evidence |

The existing [PIG README](../../applications/icepack_model/examples/idealized_pig/README.md) describes that application's input data, submit scripts, profiles, and inspected runtime results. Read it together with this handbook. A generic parameter default does not establish that an application implements the requested feature.

## Concepts to learn first

An **ensemble member** is a scientific realization identified by a stable integer, not an MPI rank. A **model communicator** contains ranks collaborating on one forecast solve. An **ensemble communicator** connects groups that hold corresponding pieces of different members. **Owned** field entries belong to this rank; **ghost** entries mirror neighbors and must not become extra analysis rows. A **state column** is the initial state or one completed model interval, while a **forecast cycle** is the zero-based interval advancing between two state columns.

`execution_mode` selects a runner. It does not choose the observation-error model, localization, physical parameters, or an appropriate MPI installation. Modes 1 and 2 have a same-input parity contract; Mode 3 is registered per application and has several distinct capability boundaries. Do not infer mathematical equivalence merely from selecting the same filter name.

## Running a production case

Every production case should have an immutable run directory containing its source identity, resolved configuration, environment, input checksums, launch command, scheduler and MPI logs, output verification, and scientific acceptance decision. A dedicated working directory may be reused only for a deliberately supported restart. Fresh imports of the configuration loader can clean that directory; see [operations](operations.md#protecting-run-directories).

## Where to find the implementation

The [architecture map](architecture.md#code-map) identifies the active drivers, analysis, storage, and adapter modules. The generated [API index](api-reference.md) covers Python modules outside the test suite and lists source symbols rather than presenting an artificial universal adapter. The [configuration key index](configuration-key-index.md) records actual loader fallback expressions with source locations. These generated files can be refreshed with `python scripts/docs/build_reference.py` from the repository root; review the diff when the code changes.

This handbook intentionally preserves historical names in commands. For example, `lorenz96` is the directory name of the lightweight example, but its current three-variable equations are those of the Lorenz-63 system. Likewise, `nurged` is an existing filename/hook spelling for the unassimilated comparison trajectory. Preserve these API spellings when running code and use accurate scientific terminology when writing about them.

## Observation coverage and result retention

[Observation coverage and inflation](observation-coverage.md) describes explicit
physical-time schedules, changing spatial support, missing observations,
truth-reuse generation and read-only run dependency inventories. It also explains
why exact initial conditions, forcing uncertainty, inflation and diagnostic
velocity balance are separate choices.
