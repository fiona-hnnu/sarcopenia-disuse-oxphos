# Sarcopenia

Run on Linux x86_64 with Java compatible with Nextflow 26.10.3, Nextflow 26.10.3, and conda on PATH. The checked-in nextflow.config specifies the plugins and explicit process environment. Install the required plugins or supply a compatible local Nextflow plugin cache. From the extracted study directory check the lock with `python3 tools/check-env-lock.py` (Python ≥3.11 and PyYAML). The lock check compares package records only. Prepare the input files at the paths in the chosen parameter JSON, or edit a local copy to point to your files.

Use the Linux bulk environment in workflows/envs/bulk. The four stages are B1 (read prepared expression data), B2 (derive signatures), B3 (cohort comparison and pooling) and B4 (calibration). Inspect their parameter templates and schemas before selecting a run, then run the corresponding Nextflow entry point. For example, after producing B1 and B2 outputs, run `nextflow run workflows/bulk/b3.nf -params-file parameters/B3_MAIN.json`. Obtain the 17 source series listed in manuscript Table 1 from GEO and the gene sets from their providers. The GEO-specific preprocessing scripts, 51 prepared expression or annotation tables, design tables, MSigDB/KEGG membership lists, and pre-freeze power simulation are outside this distribution. Rebuilding the study inputs requires additional preparation beyond these four entry points.

The MIT License applies only to the files listed in MIT-FILES.tsv. The explicit dependency list and pixi.lock record dependency versions and sources. The dependencies and third-party research materials retain their own terms. SHA256SUMS covers the entire archive.

From the study directory, after preparing the source inputs at the paths in the template:
```sh
nextflow run workflows/bulk/b1.nf -params-file parameters/B1_READ.json
```
Nextflow manages process environments using the explicit lock in its config. For manual R or Python work, optionally create a separate environment with `conda create -p "$PWD/bulk-env" --file workflows/envs/bulk/bulk.linux-64.explicit.txt`.

Run the chosen B2 signature stage before B3 or B4. Fiber marker and exclusion-set construction, gene-symbol recovery, sex inference, raw-read re-quantification and plotting scripts are outside this archive.

## Development and copyright

Kexin Li (Cosen) developed the workflow and assigned copyright in the code prepared for this release to Fen Yang. The developer confirmed the assignment on 8 December 2026. Fen Yang publishes this study-specific software archive.

## Manuscript and source

Acute Disuse Transcriptomic Signatures and Skeletal Muscle OXPHOS Downregulation in Sarcopenia: A Prespecified Reanalysis

Source snapshot `cc150c6c74dbdc7550c399c5585c4f6ed13182f6`. Version 1.4 includes portable path overrides, an updated environment checker, revised documentation and comments, and release metadata. Identify this version by the study name and the v1.4 release tag. The archive has not undergone a fresh end-to-end run with study data.
