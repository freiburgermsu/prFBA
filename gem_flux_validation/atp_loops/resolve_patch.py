#!/usr/bin/env python
"""Fix 2 (prototype for ModelSEEDpy GapfillingPkg.run_test_conditions).

As shipped (pin c2e31a0, fork 311f720 and cshenry main 3fe1991 alike): when the finished gapfilling
solution fails an ATP test, the function blocks the offending direction, calls model.optimize() and
reads the new solution WITHOUT checking that the solve succeeded. If the blocked direction was
needed for growth the problem is infeasible, and whatever values the solver holds are returned as a
solution; the integrated model then does not grow, with no error raised.

Here: if the re-solve is not optimal, reopen the blocked directions, protect them, and block another
candidate instead. When none is left, the tests split by what they mean:
  hard  ATP on the empty medium (water + protons) is forbidden by thermodynamics: return None, an
        explicit gapfill failure;
  soft  the caps on real media (1.2 x the draft's core ATP) are heuristics. A step the cell needs to
        grow (e.g. sulfate assimilation, which also allows sulfite respiration) may exceed one: keep
        the solution and list the exceeded media in resolve_log."""
from modelseedpy.fbapkg.gapfillingpkg import GapfillingPkg, logger


def run_test_conditions(self, condition_list, solution=None, max_iterations=10, _protected=None):
    protected = _protected if _protected is not None else set()
    if solution is None:
        solution = self.compute_gapfilled_solution()
    fluxes = self.modelutl.compute_flux_values_from_variables()   # the tests below discard them
    cand = [[self.model.reactions.get_by_id(r), d] for k in ("reversed", "new") for r, d in solution[k].items()]
    cand = [c for c in self.expansion_test_candidates(cand, condition_list) if (c[0].id, c[1]) not in protected]
    with self.model:
        self.knockout_gf_reactions_outside_solution(solution, fluxes)
        self.reset_objective_minimum(0, False)
        for c in condition_list:
            c["change"] = True
        filtered = self.modelutl.reaction_expansion_test(cand, condition_list)
        for c in condition_list:
            c["change"] = False
    log = self.__dict__.setdefault("resolve_log", {"retries": 0, "protected": [], "soft_exceeded": [], "outcome": "passed"})
    log["protected"] = sorted("".join(p) for p in protected)
    def keep_or_fail(why):
        """Out of moves: keep the solution if only heuristic caps are exceeded, else fail explicitly."""
        hard = [c for c in condition_list if c["media"].id == "empty"]
        with self.model:
            self.knockout_gf_reactions_outside_solution(solution, fluxes)
            self.reset_objective_minimum(0, False)
            over = []
            for c in condition_list:
                self.modelutl.apply_test_condition(dict(c, change=True))
                v = self.model.slim_optimize()
                if c["is_max_threshold"] and v == v and v >= c["threshold"]:
                    over.append([c["media"].id, round(float(v), 6), c["threshold"]])
        if hard and not any(o[0] == "empty" for o in over):
            log.update(outcome="kept, soft cap exceeded" + why, soft_exceeded=over)
            logger.warning(f"Gapfilling solution kept; ATP caps exceeded on {over}")
            return solution
        log.update(outcome="failed: makes ATP on the empty medium", soft_exceeded=over)
        return None
    if filtered is None:
        return keep_or_fail("")
    if not filtered:
        return solution
    if max_iterations <= 0:
        return keep_or_fail(" (retry limit)")
    saved = []
    for item in filtered:
        r = self.model.reactions.get_by_id(item[0].id)
        saved.append((r, item[1], r.bounds))
        if item[1] == ">":
            r.upper_bound = 0
        else:
            r.lower_bound = 0
    self.reset_objective_minimum(self.parameters["minimum_obj"])
    self.model.optimize()
    if self.model.solver.status != "optimal":
        log["retries"] += 1
        for r, d, b in reversed(saved):
            r.bounds = b
            protected.add((r.id, d))
        # same solution, other members of the loop: re-solve so its fluxes are current again
        self.model.optimize()
        if self.model.solver.status != "optimal":
            return None
    return run_test_conditions(self, condition_list, None, max_iterations - 1, protected)


def apply():
    GapfillingPkg.run_test_conditions = run_test_conditions


TOL = 1e-6


def apply_tolerance():
    """Fix 3 (prototype for MSModelUtil.test_single_condition). A test fails when value >= threshold,
    and a threshold is a multiple of the draft's own ATP (2 x on some media), so a model can sit
    exactly on it (1.0 vs 1.0). Rounding noise then fails one candidate after another and blocks
    thousands of harmless directions. Here a cap is exceeded only beyond threshold + TOL."""
    from modelseedpy.core.msmodelutl import MSModelUtil
    orig = MSModelUtil.test_single_condition

    def test_single_condition(self, condition, *a, **k):
        if condition["is_max_threshold"]:
            condition = dict(condition, threshold=condition["threshold"] + TOL)
        return orig(self, condition, *a, **k)
    MSModelUtil.test_single_condition = test_single_condition
