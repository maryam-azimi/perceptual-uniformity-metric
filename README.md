# Perceptual Uniformity Metric

MATLAB implementation of the perceptual uniformity error metric and HDR banding detection model from:

> **M. Azimi, M. Kim, G. D. Finlayson, and R. K. Mantiuk**, "A perceptual uniformity error metric for standard and high dynamic range colour spaces," *IS&T International Symposium on Electronic Imaging*, 2025.

## Overview

This repository provides the core metric for evaluating perceptual uniformity of colour spaces (Eq. 3 & 4 of the paper) and the spatio-chromatic contrast sensitivity function (CSF) based banding detection model used to predict visibility thresholds.

### Repository Structure

```
err_figs/               Core metric
  compute_uniformity_error.m   Main metric (Eq. 3 & 4)
  getThreshold.m               Perceptual threshold helper

color_difference/       HDR banding detection model
  ChromBandingModel.m          Banding model core
  ColorDiffChromBanding.m      ColorDiff interface wrapper
  SCCSF.m                      Abstract CSF base class
  SCCSF_PostReceptContrast.m   Spatio-chromatic CSF implementation
  ColorDiff.m                  Abstract color difference base class
  ellipses_human.csv           Calibration data

utils/                  Utility functions
  display_model.m              RGB to XYZ via display profile
  lin2pq.m                     PQ (SMPTE ST 2084) encoding
  pq2lin.m                     PQ decoding
  xyz2lms2006.m                XYZ to LMS (CIE 2006)
  cm_colorspace_transform.m    3x3 matrix colour space transform
  rgb2xyz_m2020.m              Rec. 2020 RGB to XYZ
  xyz2rgb_m2020.m              XYZ to Rec. 2020 RGB
  RandSampleSphere.m           Uniform sphere sampling

display_profiles/       Display calibration data
  display_profile_rec2020pq.mat   Rec. 2020 PQ display profile
```

## Requirements

- MATLAB R2019b or later
- Statistics and Machine Learning Toolbox (for `geomean`)

## Usage

```matlab
% Add all subdirectories to the MATLAB path
addpath(genpath('.'));

% Load display profile
load('display_profiles/display_profile_rec2020pq.mat');

% Set up the banding detection model as the metric
metric = ColorDiffChromBanding();

% Define colour space transform (ct) — implement or supply a
% ColorTrans01Rescaler wrapping your target colour space

% Sample colours in RGB [0,1] and directions in the transformed space
N      = 6;        % number of directions per sample
Ncube  = 100;      % number of colour samples
Nr     = Ncube;

samplesrgb = rand(Ncube, 3);                  % uniform RGB samples
dirsCT     = RandSampleSphere(N, 3);          % unit directions

% Compute the perceptual uniformity error
[E, samplesCT] = compute_uniformity_error( ...
    ct, metric, dirsCT, display_profile, samplesrgb, Nr, N, Ncube);

fprintf('Mean uniformity error: %.4f\n', mean(E));
```

## Citation

If you use this code in your research, please cite:

```bibtex
@inproceedings{azimi2025perceptual,
  title     = {A perceptual uniformity error metric for standard and high dynamic range colour spaces},
  author    = {Azimi, Maryam and Kim, Minjung and Finlayson, Graham D. and Mantiuk, Rafa{\l} K.},
  booktitle = {IS\&T International Symposium on Electronic Imaging},
  year      = {2025}
}
```

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
