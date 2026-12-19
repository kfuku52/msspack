<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=14; sha256=797b50c1d11bb656731d0e3ea2f4d5f47d56bd715badc5aabe89fe00d8f36369 -->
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

- Work directly on `main` by default.
- Do not create or switch to a feature branch unless the user explicitly asks for one.
- When the user asks to commit or push changes, commit and push them directly to `main`.
- After an explicitly requested branch is merged, delete it from both the local repository
  and the remote.

## Start here

- Read [CONTRIBUTING.md](CONTRIBUTING.md) for setup, checks by change, and delivery
  checks. Read the relevant README workflow/configuration section for user behavior.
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

## Finish

Run the applicable checks in CONTRIBUTING; before push run its delivery checks
and follow RELEASE for version/changelog policy. Report changes, commands and
Python version, passed/failed/skipped checks, and unmet external-data/tool needs.
Distinguish local checks from CI and real DDBJ validation. Do not claim skipped
external tests passed.
