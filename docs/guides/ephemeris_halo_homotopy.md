# Ephemeris halo homotopy: equation-to-code map

The homotopy deforms a corrected CR3BP halo into a DE440 ephemeris trajectory.
It does this with multiple shooting in the pulsating frame, followed by
pseudo-arclength continuation in a parameter ε that runs from 0 (CR3BP) to 1
(ephemeris). The mathematics is in
[`docs/derivations/ephemeris_halo_homotopy.tex`](../derivations/ephemeris_halo_homotopy.tex),
which is the single source of truth, and its symbols are in
[`nomenclature.tex`](../derivations/nomenclature.tex). The
[toolbox guide](toolbox.md#halo-multiple-shooting) covers the functions, their
options, and the demos and DE440 experiments.

This page maps each equation label to the code that implements it and the tests
that check it; the `% IMPL:` lines in the LaTeX name the same files.
[`CLAUDE.md`](../../CLAUDE.md#derivation--code-traceability) gives the rule that
links equations, code and tests.

## Pipeline

1. `coa.orbit.correctHalo` corrects the CR3BP halo at the ephemeris mass ratio.
   `coa.frame.lunarApsides` finds a perigee epoch to anchor the retained arc.
2. `coa.shooting.discretizeReference` turns the halo into patch states, epochs
   and durations at ε = 0. The experiments stack it one revolution at a time
   (`ephemerisHaloSupport.paddedReference`).
3. `coa.shooting.continueHomotopy` checks that this reference satisfies the ε =
   0 constraints, then continues the KKT system to ε = 1. Inside it:
   - `propagateSegment` integrates each segment with its sensitivities;
   - `continuityConstraints` assembles the defects;
   - `kktResidual` and `newtonCorrect` correct each point;
   - `pseudoArclength` chooses the steps.

## 1. Dynamics and segment sensitivities

| Label                      | Implementation                                                                                                                                                                                           | Tests                                                                                               |
| -------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------- |
| `eq:hh-dynamics`           | [`coa.shooting.homotopyRhs`](../../toolbox/+coa/+shooting/homotopyRhs.m)                                                                                                                                 | [`HomotopyRhsTest`](../../tests/unit/shooting/HomotopyRhsTest.m)                                    |
| `eq:hh-jacobian`           | [`coa.shooting.homotopyRhs`](../../toolbox/+coa/+shooting/homotopyRhs.m)                                                                                                                                 | [`HomotopyRhsTest`](../../tests/unit/shooting/HomotopyRhsTest.m)                                    |
| `eq:hh-ephemeris-jacobian` | [`coa.shooting.homotopyRhs`](../../toolbox/+coa/+shooting/homotopyRhs.m), through [`emframe.dynamics.pulsatingRotating`](../../external/ephem_integrator/toolbox/+emframe/+dynamics/pulsatingRotating.m) | [`EphemerisPulsatingAccelerationTest`](../../tests/unit/orbit/EphemerisPulsatingAccelerationTest.m) |
| `eq:hh-variational`        | [`coa.shooting.propagateSegment`](../../toolbox/+coa/+shooting/propagateSegment.m), [`coa.compiled.kernel.homotopySegment`](../../toolbox/+coa/+compiled/+kernel/homotopySegment.m)                      | [`PropagateSegmentTest`](../../tests/unit/shooting/PropagateSegmentTest.m)                          |
| `eq:hh-segment-partials`   | [`coa.shooting.propagateSegment`](../../toolbox/+coa/+shooting/propagateSegment.m)                                                                                                                       | [`PropagateSegmentTest`](../../tests/unit/shooting/PropagateSegmentTest.m)                          |

The ephemeris Jacobian's gravity, transport and forcing terms are derived in the
emframe primer (`eq:stm-jacobian`, `eq:gravity-gradient`, `eq:stm-forcing`), and
the start-epoch partial uses its flow identity (`eq:epoch-sensitivity`).

## 2. Multiple shooting and KKT system

| Label                       | Implementation                                                                                                                                                                | Tests                                                                                |
| --------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------ |
| `eq:hh-variables`           | [`coa.shooting.packVariables`](../../toolbox/+coa/+shooting/packVariables.m), [`coa.shooting.unpackVariables`](../../toolbox/+coa/+shooting/unpackVariables.m)                | [`PackVariablesTest`](../../tests/unit/shooting/PackVariablesTest.m)                 |
| `eq:hh-cost`                | [`coa.shooting.kktResidual`](../../toolbox/+coa/+shooting/kktResidual.m), weights from [`coa.shooting.leastChangeWeights`](../../toolbox/+coa/+shooting/leastChangeWeights.m) | [`ContinueHomotopyTest`](../../tests/unit/shooting/ContinueHomotopyTest.m)           |
| `eq:hh-constraints`         | [`coa.shooting.continuityConstraints`](../../toolbox/+coa/+shooting/continuityConstraints.m)                                                                                  | [`ContinuityConstraintsTest`](../../tests/unit/shooting/ContinuityConstraintsTest.m) |
| `eq:hh-constraint-jacobian` | [`coa.shooting.continuityConstraints`](../../toolbox/+coa/+shooting/continuityConstraints.m)                                                                                  | [`ContinuityConstraintsTest`](../../tests/unit/shooting/ContinuityConstraintsTest.m) |
| `eq:hh-epoch-anchor`        | [`coa.shooting.continueHomotopy`](../../toolbox/+coa/+shooting/continueHomotopy.m) (`fixed_epoch_index`)                                                                      | [`ContinueHomotopyTest`](../../tests/unit/shooting/ContinueHomotopyTest.m)           |
| `eq:hh-kkt`                 | [`coa.shooting.kktResidual`](../../toolbox/+coa/+shooting/kktResidual.m)                                                                                                      | [`KktResidualTest`](../../tests/unit/shooting/KktResidualTest.m)                     |
| `eq:hh-newton`              | [`coa.shooting.newtonCorrect`](../../toolbox/+coa/+shooting/newtonCorrect.m)                                                                                                  | [`NewtonCorrectTest`](../../tests/unit/shooting/NewtonCorrectTest.m)                 |

## 3. Pseudo-arclength continuation

| Label                | Implementation                                                                                                                                                                                                                                                                                                                                     | Tests                                                                                                                                                        |
| -------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `eq:hh-tangent`      | [`coa.shooting.pseudoArclength`](../../toolbox/+coa/+shooting/pseudoArclength.m), [`internal.landingTangent`](../../toolbox/+coa/+shooting/+internal/landingTangent.m), [`internal.normalizeTangent`](../../toolbox/+coa/+shooting/+internal/normalizeTangent.m)                                                                                   | [`PseudoArclengthPathTest`](../../tests/unit/shooting/PseudoArclengthPathTest.m)                                                                             |
| `eq:hh-arclength`    | [`coa.shooting.pseudoArclength`](../../toolbox/+coa/+shooting/pseudoArclength.m), [`internal.correctBordered`](../../toolbox/+coa/+shooting/+internal/correctBordered.m)                                                                                                                                                                           | [`PseudoArclengthPathTest`](../../tests/unit/shooting/PseudoArclengthPathTest.m), [`ContinueHomotopyTest`](../../tests/unit/shooting/ContinueHomotopyTest.m) |
| `eq:hh-step-control` | [`coa.shooting.pseudoArclength`](../../toolbox/+coa/+shooting/pseudoArclength.m), [`internal.correctBordered`](../../toolbox/+coa/+shooting/+internal/correctBordered.m), [`internal.adaptiveStepFactor`](../../toolbox/+coa/+shooting/+internal/adaptiveStepFactor.m), [`internal.judgeStep`](../../toolbox/+coa/+shooting/+internal/judgeStep.m) | [`PseudoArclengthStepControlTest`](../../tests/unit/shooting/PseudoArclengthStepControlTest.m)                                                               |

## 4. Reference halo and apsis epochs

| Label                   | Implementation                                                                                                                                                         | Tests                                                                            |
| ----------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------- |
| `eq:hh-reference`       | [`coa.shooting.discretizeReference`](../../toolbox/+coa/+shooting/discretizeReference.m), [`coa.shooting.referenceRate`](../../toolbox/+coa/+shooting/referenceRate.m) | [`DiscretizeReferenceTest`](../../tests/unit/shooting/DiscretizeReferenceTest.m) |
| `eq:hh-apsides`         | [`coa.frame.lunarApsides`](../../toolbox/+coa/+frame/lunarApsides.m)                                                                                                   | [`LunarApsidesTest`](../../tests/unit/frame/LunarApsidesTest.m)                  |
| `eq:hh-halo-correction` | [`coa.orbit.correctHalo`](../../toolbox/+coa/+orbit/correctHalo.m)                                                                                                     | [`CorrectHaloTest`](../../tests/unit/orbit/CorrectHaloTest.m)                    |

## Results and status

- The two-revolution perigee run is reported in
  [`ephemeris_halo_perigee_results.md`](../notes/ephemeris_halo_perigee_results.md).
- The eight-revolution baseline (two padding revolutions on each side) is saved
  in [`data/ephemeris_halo/`](../../data/ephemeris_halo/README.md).
  - It replaces the planned eight-epoch sweep: start epochs are subsampled from
    it rather than continued separately.
  - It meets the patch continuity measurements. Its long-arc frame check does
    not close, as expected: an unstable halo cannot be followed by one
    uninterrupted propagation at MATLAB's attainable tolerances, which is why it
    is stored as patched segments. `ephemerisHaloLongBaseline` therefore reports
    that check instead of gating on it.
