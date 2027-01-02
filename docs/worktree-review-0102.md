# Worktree reconciliation against 6146c65a

This draft groups distinct contributions for review, not a release claim.
The historical source IDs below are local provenance, not merge instructions.

- 14a151e9: JavaScript safe-integer transport. The separate qPCR round trip
  already arrived at 64a55f78. Review with the optional JS/V8 feature enabled.
- 4968c51f: local template export. Retain the current release and roadmap;
  do not infer provider validation from local workbook generation.
- 503cb391: genome/transcript/protein overview. Preserve the current Help API.
- 19470e45: [alternative starting points and placeholder evidence](tutorial/cloning-strategies.md).
  The updated lesson distinguishes a placeholder from named open intent.

## Historical GUI evidence, not current acceptance

The following November 2026 Linux captures are from the earlier interface.
See the original receipt hashes; the CD44 machine-local project path is
reduced to its basename. They do not establish current native GUI behavior.

- [CD44 receipt](screenshots/tutorial_gui_acceptance/cd44_genome_transcript_protein_gui/evidence.json):
  [command palette](screenshots/tutorial_gui_acceptance/cd44_genome_transcript_protein_gui/01-command-palette.raw.png),
  [canonical](screenshots/tutorial_gui_acceptance/cd44_genome_transcript_protein_gui/02-canonical-742aa.raw.png),
  [CD44RC](screenshots/tutorial_gui_acceptance/cd44_genome_transcript_protein_gui/03-cd44rc-139aa.raw.png).
- [TSS receipt](screenshots/tss_regulatory_view_gui/imported_20261104/evidence.json):
  [coverage](screenshots/tss_regulatory_view_gui/imported_20261104/03-imported-full-partial.raw.png),
  [hover](screenshots/tss_regulatory_view_gui/imported_20261104/04-imported-hit-hover.raw.png).

## Do not replay older implementations wholesale

The cartoon identity series is represented by 910be5ee, the claim audit
by 5f483efd and the microarray evidence by the current 07.04 lesson.
For navigation, compare 99676f94, deba324d and 9acc4765 rather than restoring
the older bd5a039e implementation. For primer alignment see the existing
[compatibility review](primer_blast_local_compatibility_plan_20261116.md).
These are supersession judgments, not byte-equivalence claims.
