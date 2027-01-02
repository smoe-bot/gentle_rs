# Prompt for Glen: measure GENtle build feedback

Steffen can forward this document as-is. The [development plan](build_feedback_plan.md)
is useful context but not required to run the baseline.

## Assignment

Glen, please measure **developer wait time after a one-line edit** on your own
isolated Linux build host. **Run G only, then stop and report.** The other
series below are follow-ups for Steffen to authorize after seeing G.
This is a baseline only. No optimization, GUI launch,
screenshots, release build, CI dispatch, commits, pushes or edits to shared
checkouts. Do not execute anything on Steffen's Mac. If resources are limited,
return the partial evidence and the next missing case rather than changing the
recipe. Report what is measured, not a projected speedup.

Repository: `smoe/gentle_rs`. Fixed measurement revision, not the current tip:
`12f5fa1be3c9e4112991e3dfb3f034c0c9117d19`.
Expected SHA-256 of the committed LF `Cargo.lock`:
`57dbd2eb213f1c02aa286579fb9be3448468a07b28bb54b1cbc4910a56121a55`.
Use a local mirror with this commit and already available locked dependencies.
If either is unavailable, ask Steffen for the exact revision or provisioning;
do not quietly change revision, resolve new dependencies or go online.

## Safety and reproducibility

1. Read `AGENTS.md`, `.cargo/config.toml`, `docs/testing.md` (isolating a long
   nextest run), and B0 in `docs/dna_feature_rendering_latency_plan.md`.
   Confirm no other build, test runner or nextest process uses the checkout
   or outputs. Use a fresh, clean, detached disposable worktree of the exact
   commit. Do not move HEAD, touch refs or commit between cases.
2. Record SHA, lock hash, OS/arch, CPU and allocation, RAM/cgroup limit, swap,
   filesystem, free space, power/load, toolchain versions and host target,
   effective Cargo configuration, jobs and relevant flags. Record the linker
   actually invoked if observable, not just the one installed. Redact
   secrets; no environment dumps. Use one fixed, already installed toolchain.
   No wrapper/compiler cache, profile overrides or custom flags for this
   baseline. Check that `RUSTC_WRAPPER`, `RUSTC_WORKSPACE_WRAPPER`, `RUSTFLAGS`,
   `CARGO_ENCODED_RUSTFLAGS`, `CARGO_INCREMENTAL`, `CARGO_BUILD_JOBS`,
   `CARGO_PROFILE_*`, `GENTLE_GIT_COMMIT` and `GIT_COMMIT_HASH` are unset
   (except the R case below). Check user, parent and target-specific settings
   too, including CI overrides. Keep the repository stack setting. If site
   policy prevents this setup, report the deviation before starting.
3. Set disk, RAM and time limits before starting. Keep logs outside the
   checkout and outputs. Use one new, empty private output directory outside
   the checkout for G and any approved C and T continuation, in that order.
   Set both `CARGO_TARGET_DIR` and `CARGO_BUILD_BUILD_DIR` to its absolute
   path. H needs its own empty directory: C and H write the same binary name.
   Run serially. Never go back to G after C or T; restores change file times.
   Check free space before each series and during builds. Stop before
   breaching the reserve or thrashing. Never run `cargo clean`, purge other
   caches or stop other jobs.
4. Save the original bytes and SHA-256 of each file below. Work on one file
   at a time in the disposable checkout only. Require exactly one match of
   the complete old string, preserve LF and all other bytes. Keep each patch
   and hash. Restore just that file from your saved bytes after each edit
   run, only if it still matches your edited hash. Verify original bytes and
   clean Git status before continuing. On unexpected changes stop, do not
   overwrite. Keep evidence and restore clean input even after a failed run.
5. Write edits and restores with new modification times; verify they are
   newer than the preceding build's input scan. Wait for a filesystem tick
   if needed. No touching unchanged files, backdating, `cp -p` or `rsync -t`.
   Check that the expected unit actually rebuilds in both directions. If it
   stays fresh unexpectedly, stop and investigate before trusting the output.

## Series and commands

Choose your usual interactive job count, capped by CPU allocation and safe
memory use. Set the shell variable `P` to that positive integer and record it.
Keep P fixed except for the final G control. If only one job fits, label the
last pair a repeat, not a parallelism comparison. Stop on memory pressure;
do not mix budgets. Use default development/test settings, export
`GENTLE_SKIP_REMOTE_TESTS=1`, and work offline in the disposable checkout.
Capture stdout, stderr and the true exit code separately. Time only the
command, not setup, byte checks, log collection or file restoration.

| Series | Command | Edits | Question |
| --- | --- | --- | --- |
| G | `cargo build -v --locked --offline -j "$P" --timings --bin gentle` | L, U, E, M, R; U again at one job | What does each change cost up to the linked desktop binary? |
| C | `cargo build -v --locked --offline -j "$P" --timings --bin gentle_cli` | None | Does the default CLI reuse G's root library? |
| T | `cargo test -v --locked --offline -j "$P" --timings --lib --no-run --message-format=json` | T, E | What does rebuilding the library test executable cost? |
| H | `cargo build -v --locked --offline -j "$P" --timings --no-default-features --bin gentle_cli` | E | Are GUI inputs absent from the headless library? |

**Budget:** G = 15 Cargo calls. If approved, C adds 1 and T adds 6 plus one
direct test: 22 Cargo calls with one cold tree in total. Optional H adds
4 calls and a second cold tree. No silent retries or new cold runs. If an
option fails, report the exact error. Do not start a full workspace test
or substitute `cargo check` for a link.

### Exact reversible edits

| ID | Path | Replace this literal | With |
| --- | --- | --- | --- |
| L | `src/bin/gentle.rs` | `Warning: could not install SIGUSR1 runtime-status diagnostics:` | `Warning: cannot install SIGUSR1 runtime-status diagnostics:` |
| U | `src/app/bench_calculator_ui.rs` | `ui.button("Calculate").clicked()` | `ui.button("Calculate now").clicked()` |
| E | `src/engine/analysis/gene_expression_map.rs` | `"Supply either comparison or reports, not both"` | `"Supply comparison or reports, but not both"` |
| M | `docs/gui/rna-read-panel.md` | `For an existing report see [Saved read ends and pileup]` | `For a saved report see [Saved read ends and pileup]` |
| T | `src/app/help_manual.rs` | `assert!(book.markdown.contains("Keep this example."));` | `assert!(book.markdown.contains("Keep this example."), "Example missing");` |

L edits only the binary crate. The library must stay fresh. U changes a
button label, E an engine diagnostic, M a chapter (not the indexes or catalog)
and T a test assertion message. Do not launch the product.

For L/U/E/M, count the new text in the actual executable before, after and
after restoring the edit. Search for the string content, not Rust syntax
(e.g. `Calculate now` for U). Expect the count to rise and return to baseline.
Use streaming searches outside the timed interval. If the literal is not
retained, do not infer staleness from that alone. Check rebuilt units, dep-info,
artifact identity and the changed object or library. Flag inconclusive
results; never count a fresh or unverified artifact as a successful edit.

R changes no file. Set
`GENTLE_GIT_COMMIT=12f5fa1be3c9e4112991e3dfb3f034c0c9117d19` for one G
invocation only, then repeat G with the variable unset. Verify that both
transitions rerun the root build script. Record the emitted build number
and source revision from its output each time. This tests restamping at a
constant SHA, not a real commit or a changed Git ref.

### G: first report

Cold means empty Cargo outputs, not a cold OS cache or dependency downloads.
A no-op repeats the preceding command unchanged. If a no-op compiles anything
or reruns the build script, keep the evidence and stop before further edits.
For each edit pair, verify the diff, build, save evidence, restore the file
and build again. Keep the reverse timing separate from the forward sample.

| Calls | G workload |
| --- | --- |
| 1-3 | Cold, no-op, no-op at P. |
| 4-5 | L, restore. Confirm the library stays fresh both times. |
| 6-7 | U, restore. |
| 8-9 | E, restore. |
| 10-11 | M, restore. |
| 12-13 | R set, R unset. |
| 14-15 | U, restore. Replace `-j "$P"` with `-j1` for both calls. |

**Stop here and report G.** Flag large forward/restore discrepancies for
a possible repeat, but do not add runs. Retain the warm tree if the budget
permits; otherwise report that further reuse is unavailable. Retire only
your own disposable outputs after saving evidence.

### Continuation only with Steffen's approval

- **C:** build once after G using the same untouched warm outputs. Check
  whether the root library is fresh and the CLI uses the same library
  artifact as G. This tests reuse, not a timed CLI edit. If the checkout,
  configuration or outputs changed, stop rather than claim a warm comparison.
- **T:** baseline, no-op, T, restore, E, restore. The test profile inherits
  dev settings but the root library test harness is a different compiler
  unit. Preserve JSON stdout separately. Do not wrap T in
  `scripts/release_build_monitor.py`: it mixes stderr and samples into stdout.
- **Only on the forward T edit**, before restoring it, locate the test
  executable from that invocation's JSON `compiler-artifact` record for
  the root package `GENtle`, library target `gentle`, test profile, not
  fresh, non-null executable. Require one match; do not guess a path.
  Run it from the checkout with `RUST_MIN_STACK=16777216` and
  `--exact app::help_manual::tests::manual_index_preserves_searchable_sections_after_legacy_links --test-threads=1`.
  Require exit 0 and exactly one passing test, not zero or ignored. Report
  build, execution and combined wall time. This filter does not reduce
  which tests get compiled. Do not run a second test after E.
- **H, optional:** in its own empty directory: cold, no-op, E, restore.
  Inspect the actual headless library's dep-info for
  `bench_calculator_ui.rs` and `rna-read-panel.md`. Do not run U or M.
  Report presence or absence separately from the top-level manual indexes
  watched unconditionally by `build.rs`. This is not a timed GUI edit.

## Return to Steffen

- One table per series: phase/edit, completed/attempted, individual wall
  seconds (median and range for repeats), largest compiler RSS, process-tree
  RSS, linker RSS if observed, peak disk occupancy and end-size delta. Include no-op
  and restore rows separately. Record artifact sizes without double-counting
  hard links. For H, also show whether a GUI unit or chapter was an input.
- Show L, U and signed U minus L at P side by side. L includes binary
  compilation and linking; the difference is a diagnostic contrast, not
  isolated library time or guaranteed savings. Compare U at P versus U
  at one job directly. Flag possible warm-up or order effects.
- For each invocation list rebuilt units, Cargo's `Dirty` reasons where
  emitted, and the relevant freshness and artifact checks. Confirm the
  root library uses `-C incremental` in the verbose compiler invocation.
  Distinguish missing evidence from evidence that no work occurred.
- Retain per-invocation commands, timestamps, exit status, wall/user/system
  times, stdout/stderr, Cargo timings HTML copied before the next invocation,
  test JSON and exact result, rebuilt units, edits and checksums, disk and
  memory samples, host description and tool versions. Supply a redacted
  manifest and accessible evidence location, not binaries or target trees.
- Time the child command with a monotonic clock. For memory, sample its
  descendants, including actual linker/driver processes; note sampling
  interval and shared-page double counting. Keep build and link attribution
  separate. Cargo unit timings are not standalone linker timings; do not
  add overlapping intervals. If using `scripts/release_build_monitor.py`,
  its polling and shutdown can distort short runs and its RSS summaries
  do not isolate the linker. Use it only as a separate diagnostic where
  appropriate. Mark unobserved metrics unavailable, never zero.
- Name the biggest observed wait in seconds, explain what rebuilt, and
  recommend **one** smallest follow-up with a counterexample that would
  change your mind. Distinguish Linux evidence from macOS/Windows and
  development builds from package or runtime acceptance. Stop and report;
  no code change or follow-up experiment is authorized.
