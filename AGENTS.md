<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=15; sha256=5b1ab97e403fd5da6de89933816e78c124a0d6d6cfc52d395f8639cf4d33824d -->
# Common agent policy

Repository-specific instructions refine or override these defaults.

## Goal and deliverables

Identify the requested outcome, deliverables and observable acceptance criteria.
Use relevant examples and contracts to choose a check that could fail. For a review,
investigation or plan, deliver that analysis. For implementation, keep working
through verification within the authorized scope. Resolve routine choices
without asking for approval of intermediate steps.

## Execution and verification

- Choose the simplest approach that meets the criteria. For long work, check
  progress against them and resume unfinished items after interruptions.
- Exercise affected behavior in the actual target. Use the repository's checks
  for the change and phase. On failure, diagnose the cause, correct it within
  scope and rerun affected checks. Change approach if progress stalls. Never
  weaken checks or hide errors to get a pass.
- If a decision, permission or dependency blocks one part, finish independent
  work. Verify the outcome of an uncertain external write before retrying.
  Stop at verified completion, an explicit limit or a concrete blocker
  with no authorized way forward.
- Finish by checking each deliverable and reviewing the diff. Report results,
  evidence and any unmet criteria, including skipped checks and blockers.

## Document editing

In Word and similar editors, use the application's default user name for new
tracked changes and comments, with configured initials as-is where supported,
unless explicitly directed otherwise. Never guess missing values or use the
assistant's name as a fallback. Preserve attribution for the original creator
and existing reviewers. Verify attribution in the saved document.

## Repository constraints

- Inspect the worktree and preserve unrelated edits. Keep the task branch or
  use the default branch for new work unless directed otherwise.
- Preserve public APIs, formats and saved data unless a breaking change is
  authorized. Update affected consumers, tests and docs together.
- Validate at trust boundaries and after relevant mutation. Reuse internal
  guarantees. Add runtime checks for concrete failure modes or requirements.
  Keep one-off audits out of normal runs.
- Require demonstrated incompatibility for library pins or upper bounds.
  Keep reproducibility locks separate.

Use the matching skill in `.agents/skills/` for the work in scope.

| Work | Skill | Acceptance |
| --- | --- | --- |
| GitHub push or release | `prepare-github-push` | Version bumped for push, protections and scope preserved |
| Software performance | `benchmark-performance` | Comparable measurements and equivalent results |
| GitHub Actions | `optimize-github-actions` | Required coverage retained, no untrusted PR code on self-hosted runners |
<!-- END KF AGENT POLICY -->

# Repository Instructions

## Git workflow

Use `main` unless the user explicitly requests a different branch. Deliver
requested commits or pushes to the intended branch. Delete a merged branch only
when authorized, checking local and remote state first.

## Start here

- Use [CONTRIBUTING.md](CONTRIBUTING.md) for setup, check selection and delivery.
  The README documents user-facing workflows and configuration.
- Enter through `src/msspack/cli.py` (commands), `workflow.py` (`run`), and
  `pipeline.py` / `pipeline_actions.py` (stage graph/actions). Config definitions,
  loading, and validation live in `config_models.py`, `config_loading.py`, and
  `config_validation.py`; MSS rendering lives in `mss_converter/`.
- Use [verify-msspack-change](.agents/skills/verify-msspack-change/SKILL.md) to
  select and interpret existing regressions. Do not require real genomes for the
  initial feedback loop.

## Contracts and data

- Preserve configured genetic codes, CDS phase/strand handling, transcript and
  duplicate-selection policies, annotation thresholds, and database/lineage choices
  unless the task explicitly changes them. Defaults are documented in
  `examples/msspack.example.toml`; its packaged template must stay synchronized.
- Preserve CLI/config compatibility and MSS annotation/FASTA semantics. Do not
  regenerate expected fixture outputs just to make tests pass. For publication,
  cache identity, and shared database changes, read
  [execution integrity](docs/execution-integrity.md). For annotation-only updates,
  read [the update contract](docs/annotation-updates.md): bases, CDS locations, and
  existing protein IDs must survive accession renaming.
- Do not edit user configs, real input datasets, shared databases, or generated
  `build/`, `dist/`, caches, submission generations, and run outputs as source.
  Species examples are sanitized; keep placeholders and fictional demo metadata.
  Copy fixtures/demo data to temporary directories for manual runs. The broad
  cleanup script also removes BUSCO downloads; it is not a prerequisite for tests.

## Acceptance

Use CONTRIBUTING's affected checks and its delivery checks before push. Follow
RELEASE for version and changelog policy. Include the Python version and
distinguish fixture results, CI and real DDBJ validation. Identify any missing
external data or tools.
