# Urban visual perception

Analysis code for **Shared and differentiated neural representations of urban scenes in the human brain**.

The study examines safety, vitality, beauty and imageability using behavioural ratings, eye tracking and fMRI. The workflow covers image-level response profiles and task differences, gaze-map similarity and thirteen gaze task effects, task activation and conjunction, beta-series functional connectivity, significance-weighted skewness, and representational similarity analysis.

## Repository structure

```text
Code/
  config/                  study parameters, participant and image manifests, ROI definitions
  matlab/
    preprocessing/         DPABI preprocessing
    atlas/                 bilateral HCPex ROI construction
    activation/            events, first-level GLM, group statistics and conjunction
    connectivity/          LSS estimation, beta-series correlations and mixed-effects models
    rsa/                   trial-pattern extraction and run-level RSA
  python/urban_perception/ behavioural, gaze, image-feature and neural-summary analyses
  r/                       mixed-effects inference for behavioural and gaze differences
  docs/                    methods, data formats and workflow documentation
  CITATION.cff             citation metadata
  LICENSE                  MIT license for the custom analysis code
```

## Software requirements

- Python 3.10 or later with NumPy, pandas, SciPy, scikit-image, Pillow and Matplotlib.
- MATLAB R2022b with Statistics and Machine Learning Toolbox and applicable image-processing functions.
- SPM12 for fMRI model estimation and NIfTI operations.
- DPABI for fMRI preprocessing.
- HCPex atlas files for ROI construction.
- R 4.2 or later for the behavioural and gaze difference models, with `lme4`, `glmmTMB`, `emmeans`, `jsonlite` and `digest`. `splines` is supplied with R. The saved-model replay route additionally requires versions compatible with the supplied RDS models.

Install the Python package from this directory:

```bash
python -m pip install -e .
```

Check the R dependencies with `Rscript r/install_dependencies.R --check`. Install missing packages explicitly with `Rscript r/install_dependencies.R --install`. Python difference commands accept `--rscript` when Rscript is not on PATH.

For Python NIfTI summaries, install `python -m pip install -e ".[neuro]"`. For the optional image-feature utilities, install `python -m pip install -e ".[features]"`. Dependency ranges are specified in `pyproject.toml` and `requirements.txt`. A Conda environment is provided in `environment.yml`.

## Study configuration

The companion data directory contains `Images`, `Behavior`, `ETHeatmap` and `fMRI`. Configure additional analysis inputs and software installations with `config/study_config.m`.

```matlab
addpath('matlab');
setup_study_paths;
cfg = study_config('/study/Data', '/study/derivatives');
cfg.spm_dir = '/software/spm12';
cfg.dpabi_dir = '/software/DPABI';
```

`config/participants.csv` identifies participants by Group and Subject. `config/subjects.txt` supplies the corresponding group/run lists for MATLAB. `config/image_id.csv` contains stimulus identifiers and experimental indices. `config/roi_definitions.csv` describes the 17 bilateral ROI labels and the 15 ROIs retained for analysis.

## Analysis workflow

| Stage | Implementation | Main output |
|---|---|---|
| Behavioural evaluation | `urban_perception.behavior` | Image-level positive-response rates and six cross-task correlations |
| Behavioural differences | `urban_perception.behavior_differences` | Signed image-composite scores, omnibus Task likelihood-ratio test, adjusted means and six BH-corrected comparisons |
| Visual attention | `urban_perception.gaze` | Duration-weighted probability maps, Pearson/SSIM similarity and bootstrap inference |
| Gaze differences | `urban_perception.eye_differences` | Thirteen omnibus Task tests in one BH family and four-task profiles, using native sampling rates |
| Preprocessing and ROIs | `run_dpabi_preprocessing`, `build_merged_hcpex_atlas` | Preprocessed time series and bilateral ROI masks |
| Task activation | `run_build_conditions`, `run_activation_first_level`, `run_activation_group_model` | Stimulus > Fixation contrasts, task T maps, omnibus F maps and pairwise differences |
| Common activation | `run_activation_conjunction` | Four-task conjunction and minimum-T map |
| Contrasts from an existing group model | `run_activation_task_differences` | Voxelwise Task F/ROI-BH, six two-sided contrasts/within-voxel BH6, signed 26-connected extent masks |
| Functional connectivity | `run_lss_first_level`, `run_beta_series_connectivity`, `fit_connectivity_task_lme` | Fisher-z connectivity for 105 edges and task-effect inference |
| Regional differentiation | `urban_perception.neural_summary` | SWS, zero-sum task coordinates and distances |
| Representational structure | `build_rsa_manifest`, `extract_rsa_patterns`, `run_rsa` | 99 x 99 neural RDMs, environmental-feature RSA-GLM and rating RSA |

### Behaviour

```bash
python -m urban_perception.behavior binary --behavior-dir ../Data/Behavior --participants config/participants.csv --output-dir outputs/behavior
python -m urban_perception.behavior online --ratings /study/online_image_means.csv --image-column File_Name --output-dir outputs/online
```

### Gaze

```bash
python -m urban_perception.gaze from-fixations --trials /study/trials_qc.csv --fixations /study/fixations.csv --participants config/participants.csv --output-dir outputs/gaze_maps
python -m urban_perception.gaze similarity --index /study/group_map_index.csv --n-bootstrap 5000 --output-dir outputs/gaze_similarity
```

### Behavioural and gaze task differences

The behavioural analysis codes positive and negative responses as +1 and -1, aggregates the 400 image profiles across tasks, and compares maximum-likelihood models with and without Task. The eye analysis uses the specified four basic, four spatial and five AOI-density endpoints. It retains native 1,000-Hz event features, without downsampling, and applies BH correction to all thirteen omnibus P values together.

The commands, required tables, exact model formulas and output definitions are in [Behavioural differences](docs/behavior_differences.md) and [Gaze differences](docs/eye_differences.md). These are model-fitting programs; saved-model replay recalculates tests from fitted full and null models rather than copying published P values. A figure-export command is documented in [Difference figures](docs/difference_figures.md).

The archived fixation-rate full/null checkpoints have different nuisance-parameter constraints. Strict eye replay rejects this pair; historical numerical replay is explicitly labelled and kept separate from validated inference. See the [code review and verification record](docs/CODE_REVIEW_20261201.md) before reusing archived models.

### Task contrasts from a previously estimated second-level model

Use `run_study_stage('activation-task-differences',cfg)` for the existing-model workflow. Set `cfg.activation_task_differences_spm` to the estimated `SPM.mat` and use a separate `cfg.activation_task_differences_root`. See [Task contrasts and validation](docs/activation_task_differences.md) for task/scan mappings, contrast validation and correction families. This route does not re-estimate the source model. Four exported task T maps alone are not its model input.

### MATLAB stages

```matlab
run_study_stage('preprocessing', cfg);
cfg = run_study_stage('atlas', cfg);
cfg = run_study_stage('conditions', cfg);
run_study_stage('activation-first', cfg);
run_study_stage('activation-group', cfg);
% For differences from an already estimated model (choose an empty output directory):
run_study_stage('activation-task-differences', cfg);
run_study_stage('conjunction', cfg);
run_study_stage('lss', cfg);
run_study_stage('connectivity', cfg);
run_study_stage('rsa-manifest', cfg);
run_study_stage('rsa-patterns', cfg);
run_study_stage('rsa', cfg);
```

Prepare environmental feature RDMs before the RSA stage:

```bash
python -m urban_perception.rsa --rdm-dir /study/feature_rdms --image-manifest config/image_id.csv --out-dir /study/derivatives/urban_rdms
```

The 99 retained trials in each run define a 99 x 99 neural RDM. Run-specific feature and rating RDMs use the same stimulus order.


## Citation and license

Citation metadata are supplied in `CITATION.cff`. Custom analysis code is released under the MIT license. Software packages, atlases and other external resources retain their respective licenses; see [Third-party resources](docs/THIRD_PARTY.md).
