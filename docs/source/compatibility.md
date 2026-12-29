# Compatibility

Jasen writes a manifest (`<sample_id>.yaml`) for each sample. `bonsai upload` from [bonsai-prp](https://github.com/SMD-Bioinformatics-Lund/bonsai-prp) reads the manifest, parses the results with [bonsai-sdk](https://github.com/SMD-Bioinformatics-Lund/bonsai-sdk) (installed as `bonsai-libs`) and sends them to [Bonsai](https://github.com/SMD-Bioinformatics-Lund/bonsai). The versions need to match for the upload to work.

| Jasen | Bonsai | bonsai-sdk | bonsai-prp | jasentool |
| --- | --- | --- | --- | --- |
| 1.5.0 | 3.0.0 | 0.5.0 | 2.0.1 | 1.3.0 |
| 1.4.0, 1.4.1 | 3.0.0 | 0.5.0 | 2.0.1 | 1.3.0 |

Use bonsai-prp 2.0.1 or later. 2.0.0 installs bonsai-sdk 0.4.0, so fields added in 0.5.0 are dropped on upload.

## Older releases

Before 1.4.0, Jasen ran bonsai-prp itself and wrote a result JSON (`analysis_result/<sample_id>_result.json`). Which Bonsai versions these releases work with was not recorded.

| Jasen | bonsai-prp |
| --- | --- |
| 1.3.0 | 1.6.1 |
| 1.2.0 | 1.5.0 |
| 1.1.2 | 1.3.3 |
| 1.1.0, 1.1.1 | 1.3.1 |

Manifests from these releases can't be uploaded with bonsai-prp 2.0.0, since they have the old `software_info` key instead of `database_info`. Rerun the sample with Jasen 1.4.0 or later to get a new manifest.
