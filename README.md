![My image](https://github.com/MariaTsantaki/FASMA-synthesis/blob/master/img/running_icon.png)

[![status](https://joss.theoj.org/papers/f7ccdb0ee866455b4565684d1407fe1f/status.svg)](https://joss.theoj.org/papers/f7ccdb0ee866455b4565684d1407fe1f)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3885291.svg)](https://doi.org/10.5281/zenodo.3885291)
 
# FASMA 2.0
**Stellar spectral analysis package.**
 
FASMA delivers the atmospheric stellar parameters (effective temperature, surface gravity, metallicity, microturbulence, macroturbulence, and rotational velocity) based on the spectral synthesis technique. The principle of this technique relies on the comparison of synthetic spectra with observations to yield the best-fit parameters under a &chi;<sup>2</sup> minimization process. FASMA 2.0 also delivers chemical abundances of 12 elements (Li, Na, Mg, Al, Si, Ca, Sc, Ti, V, Cr, Mn, and Ni).
 
The Python code runs with Python 3.9 or newer and is wrapped around the spectral synthesis package in Fortran: [MOOG version 2019](http://www.as.utexas.edu/~chris/moog.html) (Sneden et al. 1973) that we plan to update with the latest releases.
 
The spectral synthesis technique requires model atmospheres for the calculation of the synthetic spectra by MOOG, which are provided with FASMA. FASMA includes two grids of models in MOOG-readable format, [Kurucz](http://research.iac.es/proyecto/ATLAS-APOGEE/) and [MARCS](https://marcs.astro.uu.se/), that cover the parameter space of both dwarf and giant stars down to a metallicity of -5.0 dex.
 
Contact here for bugs: maria.tsantaki@inaf.it
 
See [What has changed](#what-has-changed) for the changes that affect results, in particular the parameter errors.
 
# Installation
 
**Requirements:** Python 3.9 or newer, a recent `gfortran` (for MOOG), `make`, `unzip` and `wget`.
 
Installing FASMA requires 2 simple steps.
 
**1)** Run the installation script `install_fasma.sh` in the `FASMA-synthesis` folder. It unpacks the model atmospheres, downloads MOOG and compiles it. You will be asked for your system:
'rh64' for 64-bit Linux, 'rh' for 32-bit Linux, 'maclap' for a Mac laptop, 'macdesk' for a Mac desktop.
 
```sh
$ ./install_fasma.sh
```
 
The script ends with "MOOGSILENT is installed." when MOOG compiled correctly.
 
**2)** Then install FASMA with pip:
```sh
$ pip install .
```
 
Or, if you do not have sudo access:
```sh
$ pip install --user .
```
 
The Python packages FASMA needs are installed automatically with pip (see [requirements](https://github.com/MariaTsantaki/FASMA-synthesis/blob/master/requirements.txt)): numpy, scipy, pandas, matplotlib, astropy, PyAstronomy, PyYAML and periodictable. FASMA works with NumPy 1.24 or newer, including NumPy 2.
 
To uninstall FASMA:
 
```sh
$ pip uninstall FASMA
```
 
# Usage
 
## FASMA by the configuration file
 
You can run FASMA from the terminal by setting the options in the `config.yml` file and then running, in the working directory:
 
```sh
$ fasma
```
 
If the configuration file has another name (e.g. `mystar.yml`), run:
 
```sh
$ fasma mystar.yml
```
 
FASMA writes a log file, `fasma.log`, with the steps of the run and any errors.
 
**Run each FASMA job in its own folder.** FASMA writes its working files (model atmosphere, MOOG input and output) into the folder where it runs, so two jobs running at the same time in the same folder overwrite each other's files.
 
## FASMA with scripts
 
For large lists of stars, it is preferable to use FASMA inside scripts. The configuration options are passed as a dictionary. The main functions are `FASMA()`, and `result()` to obtain the output.
 
```python
FASMA(cfgfile='config.yml', overwrite=None, **kwargs)
 
Input
 
cfgfile : str
  Configuration file (default: config.yml)
overwrite : bool
  Overwrite the synthresults.dat file (default: False)
**kwargs : dict
  Options that replace the default configuration options.
  If given, they are written to cfgfile before the run.
 
Output
 
synthresults.dat : file
  Easy readable table with results (tab separated)
```
 
```python
result()
 
Output
 
result : dict
  output parameters in dictionary
```
 
The output dictionary of `result()` includes the following:
 
```python
if 'element' is set:
  'linelist': str
  'observations': str
  'teff': float
  'logg': float
  'feh': float
  'vt': float
  'vmac': float
  'vsini': float
  'element': str
  'abund': float      # [X/H]; for Li the absolute abundance A(Li)
  'erabund': float
  'chi2': float       # reduced chi squared
  'time': int         # seconds
  'model': str
  'resolution': int
  'snr': int
  'spectrum': {
  'wave' : float,
  'flux' : float}
```
 
```python
if 'minimize' is True:
  'linelist': str
  'observations': str
  'teff': float
  'erteff': float
  'logg': float
  'erlogg': float
  'feh': float
  'erfeh': float
  'vt': float
  'ervt': float
  'vmac': float
  'ervmac': float
  'vsini': float
  'ervsini': float
  'chi2': float       # reduced chi squared
  'time': int         # seconds
  'model': str
  'resolution': int
  'snr': int
  'spectrum': {
  'wave' : float,
  'flux' : float}
```
 
The errors are explained in [Parameter errors](#parameter-errors). An error of `nan` means that the parameter ended at a limit of its allowed range and its error is undefined; an error of 0 means that the parameter was fixed.
 
The above functions can be used as in this example:
 
```python
from FASMA import FASMA
 
options = {'linelist': '/home/FASMA-synthesis/FASMA/rawLinelist/linelist.lst',
           'intervals_file': '/home/FASMA-synthesis/FASMA/rawLinelist/intervals.lst',
           'observations': '/home/FASMA-synthesis/FASMA/spectra/Sun_HARPS.fits',
           'resolution': 115000,
           'minimize': True,
           'fix_vt': True,
           'fix_vmac': True,
           'refine': True}
driver = FASMA(**options)
result = driver.result()
feh, erfeh = result['feh'], result['erfeh']
```
 
The input options are presented in the next section and have the same names as in the configuration file. The final parameters are also saved to a file (`synthresults.dat` or `synthresults_elements.dat`).
 
 
## Configuration file
 
The complete list of options of the configuration file has the following format. These are the default values:
 
```yaml
star:
  teff: 5777
  logg: 4.44
  feh: 0.0
  vmac: 3.21
  vsini: 1.9
  vt: 1.0
  autocorr_errors: True
  damping: 1
  element: False
  fix_feh: False
  fix_logg: False
  fix_teff: False
  fix_vmac: False
  fix_vsini: False
  fix_vt: False
  intervals_file: 'intervals.lst'
  limb: 0.6
  linelist: 'linelist.lst'
  minimize: False
  model: 'apogee_kurucz'
  observations: False
  plot: False
  plot_res: False
  refine: False
  resolution: null
  save: False
  snr: null
  step_flux: 3.0
  step_wave: 0.01
```
 
The configuration file (YAML format) is space sensitive and needs to include only the values which differ from the defaults. You can check that the format is correct [here](http://www.yamllint.com/). This file must be in the folder where FASMA runs.
 
There are various configuration combinations depending on what you want. **The complete paths of the line list and the interval file are mandatory. Option 2 below is recommended for the parameter determination.**
 
 
1) The simplest use of FASMA: a synthetic spectrum is created with solar values. The options not listed are set to the defaults.
 
```yaml
star:
  linelist: /home/FASMA-synthesis/FASMA/rawLinelist/linelist.lst
  intervals_file: /home/FASMA-synthesis/FASMA/rawLinelist/intervals.lst
```
 
The default line list is in the `rawLinelist` folder provided with FASMA.
 
2) For a given line list, select your options, e.g.:
 
```yaml
star:
  linelist: /home/FASMA-synthesis/FASMA/rawLinelist/linelist.lst
  intervals_file: /home/FASMA-synthesis/FASMA/rawLinelist/intervals.lst
  fix_vmac: true
  fix_vt: true
  minimize: true
  refine: true
  observations: /home/FASMA-synthesis/FASMA/spectra/Sun_HARPS.fits
  resolution: 115000
  plot: true
```
 
For the observed spectrum `Sun_HARPS.fits` with resolution 115000, FASMA starts the minimization from solar values, keeps vmac and vt fixed and uses the `refine` option (see below). This setup was used to derive parameters in Tsantaki et al. (2018). The spectral regions for the synthesis are defined in the `intervals.lst` file (option `intervals_file`). The final spectrum is plotted. For the options not listed, FASMA uses the defaults.
 
3) For a given line list and a set of initial values, a synthetic spectrum is created, saved in the `results` folder, and plotted.
 
```yaml
star:
  teff: 5777
  logg: 4.44
  vmac: 3.21
  vsini: 1.9
  vt: 1.0
  linelist: /home/FASMA-synthesis/FASMA/rawLinelist/linelist.lst
  intervals_file: /home/FASMA-synthesis/FASMA/rawLinelist/intervals.lst
  resolution: 115000
  plot: true
  save: true
```
 
4) The chemical abundance of Ti; any of the elements listed under `element` below can be used instead.
Note that for this option the line list and intervals are different from those for the stellar parameters. The options `minimize` and `element` cannot be used together: derive the parameters first, then the abundances with the parameters fixed.
 
```yaml
star:
  teff: 5777
  logg: 4.44
  vmac: 3.21
  vsini: 1.9
  vt: 1.0
  element: 'Ti'
  linelist: /home/FASMA-synthesis/FASMA/rawLinelist/elements.lst
  intervals_file: /home/FASMA-synthesis/FASMA/rawLinelist/intervals_elements.lst
  observations: /home/FASMA-synthesis/FASMA/spectra/Sun_HARPS.fits
  resolution: 115000
  plot: true
  save: true
```
 
5) For multiple stars, give one block per star:
 
```yaml
HD105:
  element: 'Ti'
  linelist: /home/FASMA-synthesis/FASMA/rawLinelist/elements.lst
  intervals_file: /home/FASMA-synthesis/FASMA/rawLinelist/intervals_elements.lst
  observations: /home/FASMA-synthesis/FASMA/spectra/HD105_HARPS.fits
  resolution: 115000
HD1156:
  element: 'Ti'
  linelist: /home/FASMA-synthesis/FASMA/rawLinelist/elements.lst
  intervals_file: /home/FASMA-synthesis/FASMA/rawLinelist/intervals_elements.lst
  observations: /home/FASMA-synthesis/FASMA/spectra/HD1156_HARPS.fits
  resolution: 115000
```
 
# Options
 
The options can be changed in the configuration file `config.yml` or passed to the `FASMA()` function.
 
1) The model atmospheres included in FASMA are `apogee_kurucz` and `marcs` (see [Model atmospheres](#model-atmospheres)).
```yaml
model:        apogee_kurucz
```
 
2) If `save` is True, the synthetic spectrum is saved in the folder `results`, in a `.spec` format that can be read with the `astropy.io.fits` module.
 
```yaml
save:         False
```
 
3) If any of these options is True, the parameter is kept fixed during the minimization.
```yaml
fix_teff:     False
fix_logg:     False
fix_feh:      False
fix_vt:       False
fix_vmac:     False
fix_vsini:    False
```
 
4) Plotting of the synthetic and observed spectra (`plot`) and of their residuals after a minimization (`plot_res`).
```yaml
plot:         False
plot_res:     False
```
 
5) The damping option of MOOG for van der Waals broadening. The accepted values are 0, 1 and 2.
```yaml
damping:      1
```
 
6) The wavelength step of the synthetic spectrum (`step_wave`) and the distance from a line within which MOOG includes its opacity (`step_flux`), both in Angstrom. These are the same options as in MOOG. At each wavelength MOOG uses only the lines within `step_flux`, so increase it to include the wings of strong lines from further away.
```yaml
step_wave:    0.01
step_flux:    3.0
```
 
7) If `minimize` is True, the minimization finds the best-fit parameters for the observed spectrum, so `observations` must be given.
```yaml
minimize:     False
```
 
8) The `refine` option refines the parameters after the minimization. After a first run, a second minimization starts with microturbulence and macroturbulence set from the parameters of the first run (empirical relations), and with bad flux points and missing lines removed. If log g reaches 5.0 in the first run, it is fixed at 4.9 in the second and its error is reported as `nan`.
```yaml
refine:       False
```
 
9) The observed spectrum, with its full path. The spectrum has to be in one of the formats below (see [Input spectra](#input-spectra)).
```yaml
observations: False
```
 
10) The files with the lines and their atomic parameters (`linelist.lst`) and with the intervals of the synthesis (`intervals.lst`). FASMA provides lists in the `rawLinelist` folder. The complete path should be given.
 
```yaml
linelist:        linelist.lst
intervals_file:  intervals.lst
```
 
11) The signal-to-noise ratio (S/N) of the observed spectrum (optional). It is used for the normalization. Otherwise, the S/N is estimated with PyAstronomy within FASMA. The estimate can differ slightly between runs (e.g. 271 or 272 for the solar HARPS spectrum); give `snr` for exactly reproducible runs. The parameter errors do not depend on the S/N (see [Parameter errors](#parameter-errors)), but the reported &chi;<sup>2</sup> does.
```yaml
snr:          null
```
 
12) The resolution of the synthetic spectrum, i.e. the resolution of the observed spectrum. It is needed for the minimization.
```yaml
resolution:   null
```
 
13) The linear limb-darkening coefficient for the rotational (vsini) broadening. The default is 0.6, but other values may suit other luminosity classes.
```yaml
limb:         0.6
```
 
14) The element whose abundance is derived. The element has to be one of: Li, Na, Mg, Al, Si, Ca, Sc, Ti, V, Cr, Mn, Ni. In this case the line list and intervals are different from those for the stellar parameters and should be `elements.lst` and `intervals_elements.lst` in the `rawLinelist` folder. For abundances, `minimize` must be False. The result is [X/H] (for Li, the absolute abundance A(Li)).
```yaml
element:      False
```
 
15) Whether the parameter errors are corrected for residuals that are correlated between neighbouring pixels (see [Parameter errors](#parameter-errors)). Set it to False to get the uncorrected errors of earlier FASMA versions.
```yaml
autocorr_errors: True
```
 
16) The number of wavelength intervals synthesised in parallel (optional). By default FASMA uses all CPU cores; set 1 to run MOOG one interval at a time.
```yaml
n_jobs:       4
```
 
# Parameter errors
 
FASMA's parameter errors are derived in three steps:
 
1. **Formal errors.** The minimization (`mpfit`) gives the covariance matrix of the parameters from the derivatives of the spectrum, assuming that each pixel has the noise 1/(S/N).
2. **Scaling by &chi;<sup>2</sup>.** The errors are multiplied by &radic;(&chi;<sup>2</sup>/dof), where dof is the number of points minus the number of free parameters. This replaces the assumed noise by the actual size of the fit residuals, so the errors do not depend on the S/N.
3. **Correlated residuals** (`autocorr_errors: True`, the default). The formal errors assume that the residuals of neighbouring pixels are independent. They are not: a line that is not perfectly reproduced leaves a residual several pixels wide, and the spectrum is oversampled. FASMA measures the correlation length &tau; of the residuals within each interval (&tau; = 1 + 2 &Sigma; &rho;(lag), summed until the autocorrelation &rho; first becomes negative) and multiplies the errors by &radic;&tau;. The value is printed, e.g. `Residuals correlated over 36.0 pixels: errors multiplied by 6.00`.
 
For the solar HARPS spectrum with the default line list, &tau; is about 36 pixels, so the errors are about 6 times larger than without the correction (Teff 37 K instead of 6 K, log g 0.054 instead of 0.009, [Fe/H] 0.024 instead of 0.004).
 
A parameter that ends at a limit of its allowed range has an undefined error, reported as `nan` with a warning. The limits are: Teff 3500–30000 K, log g 0–5 and [Fe/H] -5 to +1.5 with Kurucz models; Teff 3000–8000 K, log g 0–5 and [Fe/H] -4 to +1 with MARCS models; 0–9.99 km/s for vt, 0–15 km/s for vmac, 0–120 km/s for vsini; -2 to 5 for abundances. Fixed parameters have an error of 0.
 
These errors describe the precision of the fit. They do not include systematic uncertainties from the line list, the model atmospheres or the LTE assumption.
 
# Model atmospheres
 
For a set of parameters (Teff, log g, [Fe/H]), a model atmosphere is interpolated from the grid and written to `out.atm`, a table of the physical properties (temperature, pressure, etc.) at each layer.
 
- **Interpolation.** FASMA interpolates linearly between the surrounding grid models, layer by layer. The temperature is interpolated linearly; the column mass (RHOX), gas pressure, electron density and opacity are interpolated in log, because they change roughly exponentially across the grid (linear interpolation overestimated the gas pressure by about 0.03 dex between log g grid points).
- **Grid gaps and edges.** Both grids have gaps, e.g. no MARCS models of hot, low-gravity stars. If any of the surrounding models is missing, FASMA moves the parameters to the nearest point where all surrounding models exist, uses that point, and prints a warning such as:
  `Warning: marcs models are missing around Teff=8000, logg=0.00, [Fe/H]=0.00; using the nearest point covered by the grid: Teff=7750, logg=2.00, [Fe/H]=0.00`
- **Grid ranges.** Kurucz: Teff 3500–30000 K, log g 0–5, [Fe/H] -5 to +1.5. MARCS: Teff 2500–8000 K, log g 0–5, [Fe/H] -5 to +1.
 
The model files are read once per session and kept in memory, so repeated interpolations during a minimization are fast.
 
# Inputs
 
## Input spectra
 
The main input is the stellar spectrum, which has to be in one of these formats:
 
1) a text file (.dat or .txt) with 2 columns: wavelength and flux.
 
2) a fits file (.fits). FASMA reads fits files from the ESO archive (ESO SDP 1D spectrum) and 1D files with the keywords 'CRVAL1' and 'CDELT1' in their header.
 
3) a csv file (.csv) with the wavelength in the first column and the flux in the second.
 
4) a table fits format (.spec). This is the format in which FASMA saves synthetic spectra if requested.
 
**FASMA assumes that the wavelength is in Angstrom and that the spectrum has been corrected for radial velocity shifts.** This is an example of how to correct for such [RV shifts](https://github.com/MariaTsantaki/RV_correction).
We advise the fits format, as fits files are read much faster than text files.
 
## Input line lists
 
1) `linelist.lst` -- the line list for the derivation of stellar parameters as tested in [Tsantaki et al. (2018)](https://ui.adsabs.harvard.edu/abs/2018MNRAS.473.5066T/abstract)
2) `intervals.lst` -- the spectral regions for the spectral synthesis
3) `elements.lst` -- the line list for the derivation of chemical abundances, from [VALD](http://vald.astro.uu.se/)
4) `intervals_elements.lst` -- the lines of each element, from which the intervals are built (±2 Å around each line), from [Adibekyan et al. (2015)](https://ui.adsabs.harvard.edu/abs/2015A%26A...583A..94A/abstract) and [Delgado-Mena et al. (2015)](https://www.aanda.org/articles/aa/abs/2014/02/aa21493-13/aa21493-13.html)
 
The files are tab separated and can be adapted, e.g. by adding more lines or elements. Lines in the intervals file that start with `#` are skipped. Check that every interval contains lines in the line list: an interval without lines is synthesised as flat continuum.
 
# Outputs
 
**The stellar parameters are saved in `synthresults.dat` and the chemical abundances in `synthresults_elements.dat`.**
 
Files written in the working folder:
 
- `out.atm` -- the interpolated model atmosphere.
- `linelist.moog` -- the line list in MOOG format.
- `_fasma_moog/` -- a scratch folder with one subfolder per interval, where MOOG runs. Each holds its MOOG configuration (`batch.par`), the lines of that interval (`linelist.moog`), the raw synthetic spectrum without broadening (`summary.out`) and MOOG's summary (`result.out`). This folder can be deleted after a run.
- `fasma.log` -- the log of the run.
- `results/` -- the saved spectra, if `save` is True.
 
# Documentation
 
This content is also included [here](https://github.com/MariaTsantaki/FASMA-synthesis/blob/master/manual/Manual_fasma.pdf) as a manual for easy access. Moreover, we provide documentation of the functions in the `docs` folder, which can be built with `make html`.
 
# Testing
 
There are basic tests for the solar spectrum in `FASMA/tests`. Install the test requirements and run them with pytest:
 
```sh
$ pip install -r test_requirements.txt
$ python -m pytest FASMA/tests
```
 
# What has changed
 
Changes that affect results:
 
- **Parameter errors** are corrected for correlated residuals (`autocorr_errors`, on by default), which makes them several times larger than before. The degrees of freedom now count only the free parameters. Parameters that end at a limit get an error of `nan` instead of 0.
- **Model interpolation** is done in log for RHOX, gas pressure, electron density and opacity, which removes a bias in the gas pressure between log g grid points. Synthetic spectra change by up to ~0.015 in normalised flux, most between log g grid points.
- **Grid gaps and edges** are handled by moving to the nearest point covered by the grid, with a warning. Before, distant models could be substituted without warning, which gave wrong or NaN atmospheres, or errors.
 
Other changes:
 
- About 2–3 times faster on a multi-core machine: MOOG runs the intervals in parallel (`n_jobs`), each with only the lines near it; the rotational and macroturbulent broadening and the model interpolation are computed faster. The synthetic spectra are unchanged by these speed-ups.
- Works with NumPy 2 and current versions of SciPy, pandas and astropy (Python 3.9 or newer).
- Fixed: abundance mode crashed with current NumPy, and `result()` returned `nan` for every element except Li.
 
# Contributing
 
FASMA needs input to improve. Users are welcome to ask questions, propose new features or report bugs, either by opening an issue on GitHub (preferably) or by contacting maria.tsantaki@inaf.it
 
 
# AUTHORS
 
   * [M. Tsantaki](https://github.com/MariaTsantaki)
   * [D. Andreasen](https://github.com/DanielAndreasen)
   * [G. Teixeira](https://github.com/gdcteixeira)
 
