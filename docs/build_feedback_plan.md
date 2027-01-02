# Faster GENtle development builds

**Revised pilot for Steffen.** No new measurements yet.
This is the development-build part of [B0](dna_feature_rendering_latency_plan.md#b0---build-feedback-independent-of-runtime-hypotheses),
not a change to the release gate. Forward the current [measurement brief](build_feedback_glen_prompt.md)
to Glen, starting with G only. It is not part of the revision to be measured.

The [original review request](build_feedback_claude_review_prompt.md) records
the proposal at `1a5c39ad`: four cold builds and 36 Cargo invocations at one
job. Claude's read-only verdict was **revise first**: use a realistic job
count, separate binary and library edits, exercise build stamping and guard
against stale outputs. The revised pilot below uses one cold build for G/C/T
and treats the binary edit as a comparison, not a pure linker measurement.

## Decision to make

Which single change most reduces the wait between saving a small edit and
getting a usable executable or test result, without spending more disk than we
can afford? Start with **warm GUI edit to linked desktop binary**. Track the
same loop for engine edits, manual edits and a library test separately. Track
clean builds, no-op invocations, CLI isolation and peak memory as controls.
Do not average them into one score. Halving the primary wait is a stretch goal,
not a forecast, release criterion or CI timeout.

**Fixed reference:** `12f5fa1be3c9e4112991e3dfb3f034c0c9117d19`.
Claude read a later checkout (`b6271a57`); the literal edits were checked
against the fixed reference. Agree on any replacement and repeat the baseline.
Do not silently substitute a moving branch.

## Evidence and limits

- [The dev profile](../Cargo.toml) already uses incremental builds, 256
  codegen units, `debug = 1` and no dependency debug info under the wildcard
  override. JS/Lua are opt-in. No proposal to "enable incremental" or change
  installers: the [package policy](architecture.md) uses `package-opt2`.
- [The root library](../src/lib.rs) still includes the app, DNA viewer,
  engine and shell. Selecting only `--bin gentle_cli` does not turn off
  `desktop-gui` or `screenshot-capture`. The current [GUI crate](../crates/gentle-gui/src/lib.rs)
  owns only icons, theme and backdrop. The [manual inventory](../src/app/help_manual_sources.rs)
  embeds 147 Markdown sources at the reference. An existing local CLI
  dependency file also listed GUI files and those chapters. This demonstrates
  coupling, not time spent. Check what actually rebuilds.
- [build.rs](../build.rs) watches Git refs, revision overrides and both manual
  indexes even without desktop features. Each run emits a time-based display
  version as well as source metadata consumed by [the library](../src/about.rs).
  An index edit, a chapter edit and a revision change are different inputs.
  Do not remove provenance to improve a benchmark.
- The [historical Linux comparison](dna_feature_rendering_latency_plan.md#b0---build-feedback-independent-of-runtime-hypotheses)
  reduced cold wall time from 18:58 to 16:51, but changed both package settings
  and crate boundaries. Neither that result nor local binary sizes identify
  today's bottleneck. A slow test suite is not evidence of a slow linker.

## Measurement and implementation order

| Stage | Deliverable | Decision before proceeding |
| --- | --- | --- |
| B0.1 | Glen's same-host GUI pilot and raw artifacts | Stop and report after G. If the no-op rebuilds, investigate before any edits. Decide if CLI or test measurements are needed. |
| B0.2 | A short developer recipe for the fastest *equivalent* focused loop | Prefer target selection over code changes. If this meets the need, stop. |
| B0.3 | One reversible experiment in a separate branch, selected from the evidence below | Compare with an unchanged control. Keep, reject or repeat; do not stack unmeasured changes. |
| B0.4 | Only if a persistent root-library cost remains: one small extraction proposal | Require owner approval of its dependency graph, compatibility tests and rollback before coding. |

### Diagnostic pilot

Follow the [measurement brief](build_feedback_glen_prompt.md). Use one fixed,
memory-safe interactive job count P. Keep each restore separate from its edit.

| Series | Cargo calls | Evidence sought |
| --- | ---: | --- |
| G: desktop | 15 | Cold build, two no-ops, then binary-only diagnostic (L), button (U), engine diagnostic (E), embedded chapter (M), revision override (R) and U again at one job, each with a restore. |
| C: default CLI | 1 | Does the CLI reuse G's root library? Inspect the actual artifact, not CLI elapsed time as a proxy for rebuilding the GUI. |
| T: library tests | 6 | Baseline, no-op, test-only change and E, each change with a restore. Time one direct passing test separately, only on the test-only change. |
| H: optional headless CLI | 4 | Separate cold output, no-op, E and restore. Check dependency inputs for the GUI module and chapter, not just the indexes. |

G alone is the first deliverable. G, C and T run serially in the same private
tree (22 calls plus one test); H adds a second cold tree only if approved.
T inherits development settings but compiles a test harness. A shared
directory does not guarantee shared compiler units. Never compare cold and
warm totals as a feature speedup.

L includes binary compilation and linking. Report U, L and the signed
difference U - L at P. Different inputs can change downstream work, so the
difference is neither isolated library time nor a bound on extraction gains.
Only U is repeated at one job: compare U directly, not two U - L values.
R toggles an environment trigger at the same SHA. It tests the cost of a
restamp, not an actual commit, a changed SHA or the frequency of that cost.

### Low-cost development loop

For prose-only changes, [the manual reader](../src/app/help_docs.rs) can
reload an existing build's external book when its catalog matches and all
chapters are present. Verify the app resolves the edited tree, not a packaged
copy or embedded fallback. This previews text without compiling; it does not
validate the embedded book or prevent a later rebuild. Keep one warm checkout
for development; a documentation checkout need not have its own build tree.

## Choose by observed cost

| If the evidence shows... | Smallest experiment | Required guard |
| --- | --- | --- |
| Unchanged inputs still trigger work | Find the dirty unit and its input, including build stamp, generated files, environment and feature churn. | No stale revision, resource, manual or project metadata. |
| Unneeded targets or GUI dependencies | Use a single named binary, headless CLI/MCP where appropriate, `--lib` for library tests, `--test NAME` for integration tests, or `-p` for an extracted package. Use check-only for type feedback, not link validation. | Confirm expected tests actually run. Never replace GUI parity or the full workspace gates with a filtered run. |
| R costs about as much as U and restamps are frequent in practice | Investigate metadata invalidation first. Trace which consumers need compile-time identity before proposing a change. | Preserve source revision, display version, exports and package provenance. Changing the timestamp alone may not prevent rebuilds. |
| L takes roughly half of U or more | Inspect binary and linker activity before extraction. Consider a separate trial of `CARGO_PROFILE_DEV_DEBUG=line-tables-only` instead of `debug = 1`. | This is a triage heuristic, not a measured link fraction. Keep the debuggable default and account for duplicate caches. |
| U at P differs materially from U at one job | Repeat alternating the job counts at fixed inputs before recommending a local job setting. | Check memory pressure, order effects and actual rebuilt units. Do not extrapolate to CI. |
| E is much slower in T than G | Inspect test-only dependencies and compilation before moving tests. | Preserve private API coverage; distinguish compilation from executing a test. |
| Cold dependencies dominate | Inspect resolved features first. Trial removal of redundant Glow only if WGPU covers all intended paths; separately audit image codecs, including indirect requests. | Native renderer, accessibility, clipboard, fonts, platform backends and window repro; preserve TIFF, JPEG, PNG, manual images and supported exports. |
| Repeated fresh worktrees dominate | Compare reuse of a dedicated warm checkout against a bounded external compiler cache, accounting for misses, incremental incompatibilities and total disk use. | Never share mutable Cargo outputs across concurrent worktrees or cache private sources remotely without approval. |
| U consistently exceeds L at P and the root library dominates the critical path | Map one independent helper to an existing lower crate with stable re-exports. Do not move `GENtleApp` or the DNA viewer ahead of engine and shell boundaries. | Moving code into a dependency can still rebuild its parents. Drop the proposal if the same expensive work remains. |

Changes to CLI defaults, feature policy, CI caching, packaging or a broad
GUI/engine split are **not** pre-approved. Preserve [DEC-006/007](decisions.md#dec-006-workspace-extraction-order),
the [workspace direction](workspace_split_plan.md) and complete offline manual
fallback. No dynamic linking, per-feature crate proliferation, duplicated
biology or weakening of tests. Keep [private worktree outputs](testing.md#isolating-a-long-nextest-run).
Prefer retaining one warm development tree over recurring full cleans.

## Decision record

For each candidate record its single hypothesis, base and candidate SHAs,
effective inputs, same-host paired results, actual rebuilt units, median
seconds saved, spread, peak RSS, disk high-water mark, failures and rollback.
Predeclare the primary case and resource budget. Measure at least five paired
warm observations per side with balanced order, independent warm outputs and
the same input transitions. Report raw pairs; repeat if the apparent gain is
within baseline variation or reverses with order. Do not infer a platform win
from another OS. Reject correctness regressions and unapproved disk or memory
growth. Revert the isolated experiment if it does not earn its cost.

Linux can reveal candidate dependencies and invalidation triggers. Confirm
them on the target platform before extrapolating. Link times, compiler
parallelism, memory and artifact sizes are host-specific. Only after explicit
permission for local builds, a macOS sanity check could use an existing warm
tree, one no-op and three alternating U/L pairs with restores. This would
not replace a paired before/after comparison.

Require focused functional checks for the affected surface and unchanged
normal CI/release gates, including the default-feature parity suites
(`capability_registry_parity`, `mcp_capability_surface`, `parity_matrix_freshness`).
[DEC-039](decisions.md#dec-039-external-auditor-owns-the-performance-verdict)
reserves performance conclusions for independent evidence. Glen reports;
Steffen chooses the next slice. This draft authorizes no local Rust/Cargo
runs, source edits, releases or automatic dispatch.
