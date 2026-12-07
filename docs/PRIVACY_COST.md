# Public data, privacy and cost

## Privacy boundary

This repository contains original generic glue code and deterministic synthetic fixtures. It neither checks out nor accesses a private research repository. Workflow token permission is only `contents: read`; checkout credential persistence is disabled. No secrets, external compute accounts, deployment credentials or private-repo tokens are needed.

A public repository makes code, all branches/history, workflow definitions, dispatch choices, logs, results and artifacts potentially visible or shareable. Public datasets can still reveal an unpublished hypothesis through accession choice, group labels, gene sets, comparisons and interpretation. Do not send unpublished research plans, restricted participant data, clinical data, private identifiers, credentials or private manuscripts through this repo. GitHub masking and .gitignore are not privacy controls. Deleting a file later does not undo prior exposure or public clones.

`public_data_confirmed` is an acknowledgement, not automatic privacy validation. `upload_results` is opt-in, defaults off and retains artifacts for one day. Logs and summaries still exist when upload is off. Input files and preprocessing are never inferred to be publishable just because a study is in GEO. Check consent, access conditions, dataset terms and metadata before use. The engine does not upload analysis results back into Git history or contact any private repository.

## Costs and resource limits

Checked 2026-12-07 against [GitHub Actions billing](https://docs.github.com/en/billing/concepts/product-billing/github-actions) and [standard runner documentation](https://docs.github.com/en/actions/reference/runners/github-hosted-runners): **standard GitHub-hosted runner compute for public repositories is free**. Larger runners are billed even for public repos. This workflow uses the ordinary `ubuntu-24.04` label, not a larger or self-hosted runner.

This is not a blanket $0 guarantee. Artifact/cache storage policies and allowances, private-repository runs, external data services, egress, paid runners, dependencies and future policy changes require separate review. No account billing/budget settings were inspected or changed. This workflow disables dependency caching, defaults artifact upload off and retains opt-in artifacts for one day. Check account [billing](https://github.com/settings/billing) before enabling other resources. Never enter payment credentials to make this pipeline run.

The job timeout is 60 minutes including package installation; compute step is 14 minutes plus 30-second termination grace. Analysis process virtual address space is capped at 10 GiB and each output file at 100 MiB; these are Linux process limits, not full-job aggregate memory/disk quotas. BLAS/OpenMP and compilation request at most two threads; fgsea explicitly uses SerialParam. Matrix dimensions are bounded in code. Artifact manifests reject >20 MiB per output tree. The standard runner's own resource limits also apply.

Manual dispatch only; no schedule, push trigger, PR trigger, remote arbitrary URL download, automatic retry or paid compute fallback. Dependency installers need network access to official package services; the compute smoke test itself uses synthetic local data. For large FASTQ/BAM workloads use a separately budgeted HPC/cloud workflow, not this matrix-level engine.
