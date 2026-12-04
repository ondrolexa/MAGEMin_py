# Results API

The output of [`MAGEMin.compute()`][magemin.core.MAGEMin.compute]: an
[`EquilibriumResult`][magemin.results.EquilibriumResult] holding system-level properties plus three
tuples of nested per-phase dataclasses.

Every field here is a plain Python value (str/int/float/tuple), fully copied out of MAGEMin's C
output struct at the moment `compute()` returns -- none of it depends on the underlying `MAGEMin`
handle staying open or unreused.

::: magemin.results.EquilibriumResult

::: magemin.results.SolutionPhase

::: magemin.results.MetastableSolutionPhase

::: magemin.results.PurePhase

::: magemin.results.FinalNewtonSystem

## Single solution phases

Returned by [`MAGEMin.solution_phase_info`][magemin.core.MAGEMin.solution_phase_info],
[`evaluate_solution_phase`][magemin.core.MAGEMin.evaluate_solution_phase],
[`minimize_solution_phase`][magemin.core.MAGEMin.minimize_solution_phase] and
[`max_driving_force`][magemin.core.MAGEMin.max_driving_force].

::: magemin.results.SolutionPhaseInfo

::: magemin.results.SolutionPhaseEvaluation

::: magemin.results.SolutionPhaseMinimum
