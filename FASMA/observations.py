# -*- coding: utf8 -*-

# My imports
from __future__ import division
import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline
from astropy.io import fits
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull
from scipy.signal import savgol_filter
import scipy.interpolate as interp

def eso_fits(hdulist):
    '''A little demo utility to illustrate the ESO SDP 1D spectrum file format.
    2017-Aug-08, archive(at)eso.org
    The ESO 1D spectral format is compliant with the IVOA Spectrum data model.
    Both the SPECTRUM 1.0 and SPECTRUM 2.0 versions are supported.
    References:
    ESO SDP standard: http://www.eso.org/sci/observing/phase3/p3sdpstd.pdf
    ESO SDP FAQ page: http://www.eso.org/sci/observing/phase3/faq.html
    This script:      http://archive.eso.org/cms/eso-data/help/1dspectra.html

    Output
    -----
    wave : raw observed wavelength
    flux : raw observed flux
    '''

    phu = hdulist[0].header           # Primary Header Unit: metadata
    scihead = hdulist[1].header       # Header of the first FITS extension: metadata
    scidata = hdulist[1].data         # Data in the first FITS extension: the spectrum

    # Checking some compliance
    # 1. keyword PRODCATG must be present in primary header unit
    prodcatg = phu['PRODCATG']
    # 2. value of keyword PRODCATG must match SCIENCE.SPECTRUM*
    if not prodcatg.startswith('SCIENCE.SPECTRUM'):
        errorMessage = "Expected header keyword: PRODCATG = 'SCIENCE.SPECTRUM'\nFound: PRODCATG = '%s'\nFile not compliant with the 1d spectrum specifications\nof the ESO Science Data Product standard." % prodcatg
        print('NOT COMPLIANT')
        print(errorMessage)
        return None

    # 3. Various keywords must be defined, among them the ones here below:
    try:
        origfile = phu['ORIGFILE']    # Original filename as assigned by the data provider
        instrume = phu['INSTRUME']  # Name of the instrument
        wavelmin = phu['WAVELMIN']  # Minimum wavelength in nm
        wavelmax = phu['WAVELMAX']  # Maximum wavelength in nm
        respower = phu['SPEC_RES']  # Spectral resolving power (lambda / delta_lambda)
        snr      = phu['SNR']       # Signal to Noise Ratio
        specaxisucd  = scihead['TUCD1'] # Gives the type of spectral axis (see SPECTRAL AXIS below)
    except:
        errorMessage='File not compliant with the 1D spectrum specifications of the ESO Science Data Product standard; some of the mandatory keywords were not found in primary header unit'
        print('fNOT COMPLIANT')
        print('ERROR = %s' % (errorMessage))
        return None

    # SPECTRAL AXIS: could be either wavelength, frequency, or energy;
    # if wavelength, the distinction between wavelength in air or in vacuum is provided by the presence of the obs.atmos token in the TUCD1.
    # the variable spectype will carry to whole info.
    spectype = None
    if specaxisucd.startswith('em.wl'):
        if specaxisucd == 'em.wl':
            spectype = 'wavelength in vacuum (TUCD1=%s)' % specaxisucd
        elif specaxisucd == 'em.wl;obs.atmos':
            spectype = 'wavelength in air (TUCD1=%s)' % specaxisucd
        else:
            spectype = 'wavelength (TUCD1=%s)' % specaxisucd
    elif specaxisucd.startswith('em.freq'):
        spectype = 'frequency (TUCD1=%s)' % specaxisucd
    elif specaxisucd.startswith('em.ener'):
        spectype = 'energy (TUCD1=%s)' % specaxisucd

    # TFIELDS is a required FITS binary table keyword
    try:
        tfields=int(scihead['TFIELDS'])
    except:
        print('File is not a valid ESO SDP 1d spectrum (TFIELDS keyword missing)')
        return None

    # METADATA PART
    # Reading name, unit, utype for each column (array) in the FITS binary table (extension 1).
    name = []
    unit = []
    utype = [] # lowercase utype string: for case-insensitive matches
    Utype = [] # original utype, with case preserved: for display
    for i in range(1, tfields+1):
        thisname = scihead['TTYPE'+str(i)]
        try:
            thisunit = scihead['TUNIT'+str(i)]
        except:
            thisunit=""
        try:
            thisutype=scihead['TUTYP'+str(i)]
        except:
            thisutype='no_utype_assigned:field_not_part_of_the_standard'
        name.append(thisname)
        unit.append(thisunit)
        utype.append(thisutype.lower())
        Utype.append(thisutype)

    # Recognising the main scientific arrays (spectral, flux and flux error) and the "other" ones.
    # A 1D spectrum can contain several flux (and fluxerror) arrays, but one is defined to be the best.
    # The best one can be recognised by the (lowercased) utype which is either "spectrum.data.fluxaxis.value" or "spec:data.fluxaxis.value".
    other_arrays = []  # It will contain the indeces of the fields not considered main arrays. FITS indeces starts from 1!
    # Getting the indexes of the FITS columns
    # for the main spectral array (ispec), flux array (iflux), and flux_error (ierr) array:
    for i in range(1, tfields+1):
        # Remember that the index of Python arrays starts from 0, while the FITS index from 1.
        tutyp=utype[i-1]
        # The ESO Science Data Product standard format
        # prescribes the spectral axis to be stored in column 1;
        # there would be no need to look for it, but we need the other_arrays anyway.
        # The TUTYPn keywords follow either the Spectrum Data Model standard v1.1 for spectra with a single flux array,
        # or the Spectral Data Model standard v2.0 for spectra with any number of flux arrays
        # These data model standards are available from the International Virtual Observatory Alliance
        # web site at: http://ivoa.net/documents/
        if tutyp == 'spectrum.data.spectralaxis.value':
            ispec = i
        elif tutyp == 'spec:data.spectralaxis.value':
            ispec = i
        elif tutyp == 'spectrum.data.fluxaxis.value':
            iflux = i
        elif tutyp == 'spec:data.fluxaxis.value':
            iflux = i
        elif tutyp == 'spectrum.data.fluxaxis.accuracy.staterror':
            ierr  = i
        elif tutyp == 'spec:data.fluxaxis.accuracy.staterror':
            ierr  = i
        else:
            # Storing the indeces of other, not considered main, arrays:
            other_arrays.append( i )

    # Main arrays:
    wave = np.array(scidata[0][ispec - 1])
    flux = np.array(scidata[0][iflux - 1])
    wave = np.array(wave, dtype=float)
    flux = np.array(flux, dtype=float)
    return wave, flux

def mad(data, axis=None):
    '''Function to calculate the median average deviation.
    '''

    return np.median(np.absolute(data - np.median(data, axis)), axis)

def local_norm_(obs_fname, r, snr=100, percentile=95, smooth=5, sigma_clip=3, window=10, poly_order=3):
     # Define the area of Normalization
    start_norm = r[0] - 2.0
    end_norm = r[1] + 2.0 

    # Read observations
    wave, flux, delta_l = read_observations(obs_fname, start_norm, end_norm)

    # Apply Savitzky-Golay filter to reduce noise before continuum selection
    smoothed_flux = savgol_filter(flux, window_length=window, polyorder=poly_order)

    # Select high-flux points for continuum estimation
    threshold = np.percentile(smoothed_flux, percentile)
    mask = smoothed_flux > threshold
    cont_wave, cont_flux = wave[mask], flux[mask]  # Use original flux here

    # Apply sigma clipping to remove noise spikes
    median_flux = np.median(cont_flux)
    std_flux = np.std(cont_flux)
    clean_mask = (cont_flux > median_flux - sigma_clip * std_flux) & (cont_flux < median_flux + sigma_clip * std_flux)
    cont_wave, cont_flux = cont_wave[clean_mask], cont_flux[clean_mask]

    # Apply convex hull to the filtered points
    points = np.column_stack((cont_wave, cont_flux))
    hull = ConvexHull(points)

    # Extract upper boundary (continuum points)
    hull_wave = points[hull.vertices, 0]
    hull_flux = points[hull.vertices, 1]

    # Sort the points (convex hull does not guarantee order)
    sorted_idx = np.argsort(hull_wave)
    hull_wave, hull_flux = hull_wave[sorted_idx], hull_flux[sorted_idx]

    # Spline interpolation for a smooth continuum
    spline = interp.UnivariateSpline(hull_wave, hull_flux, s=smooth)
    continuum = spline(wave)

    # Normalize the spectrum
    norm_flux = flux / continuum
    delta_l = wave[1] - wave[0]
    return wave, norm_flux, delta_l

def local_norm(obs_fname, r, snr, plot=False):
    '''Very local Normalization function. Makes a linear fit from the maximum points
    of each segment.
    Input
    -----
    obs_fname : observations file
    r : range of the interval
    plot: True to visual check if normalization is correct, default: False

    Output
    ------
    wave : wavelength
    new_flux : normalized flux
    delta_l : wavelenghth spacing
    '''

    # Define the area of Normalization
    start_norm = r[0] - 3.0
    end_norm = r[1] + 3.0
    # Transform SNR to noise
    if snr is None:
        noise = 0.0
    else:
        snr = float(snr)
        noise = 1.0 / snr
    # Read observations
    wave_obs, flux_obs, delta_l = read_observations(obs_fname, start_norm, end_norm)

    flux_obs = flux_obs / np.median(flux_obs)
    # Clean for cosmic rays
    med = np.median(flux_obs)
    sig = mad(flux_obs)
    flux_clean = np.where(flux_obs < (med + (sig * 3.0)), flux_obs, med)
    flux_obs = flux_clean

    # Normalization process
    pol_fit = np.polyfit(wave_obs, flux_obs, 2)
    fit_line = np.poly1d(pol_fit)
    for i in range(10):
        condition = flux_obs - fit_line(wave_obs) + (1.41 * noise) > 0.0
        cont_wl = wave_obs[condition]
        cont_fl = flux_obs[condition]
        pol_fit_new = np.polyfit(cont_wl, cont_fl, 2)
        fit_line = np.poly1d(pol_fit_new)

    new_flux = flux_obs / fit_line(wave_obs)
    # Cut to original region
    wave = wave_obs[np.where((wave_obs >= float(r[0])) & (wave_obs <= float(r[1])))]
    new_flux = new_flux[np.where((wave_obs >= float(r[0])) & (wave_obs <= float(r[1])))]

    # This plot is silent
    if plot:
        plt.plot(wave_obs, flux_obs, label='raw spectrum')
        plt.plot(cont_wl, cont_fl, 'o')
        plt.xlabel(r'Wavelength $\AA{}$')
        plt.ylabel('Normalized flux')
        plt.legend(loc='best', frameon=False)
        plt.grid(True)
        plt.show()

        x = [start_norm, end_norm]
        y = [1.0, 1.0]
        plt.plot(x, y)
        plt.plot(wave, new_flux, label='normalized')
        plt.xlabel(r'Wavelength $\AA{}$')
        plt.ylabel('Normalized flux')
        plt.legend(loc='best', frameon=False)
        plt.grid(True)
        plt.show()

    return wave, new_flux, delta_l

def read_observations(fname, start_synth, end_synth):
    '''Read observed spectrum of different types and return wavelength and flux.
    Input
    -----
    fname : filename of the spectrum. These are the approved formats: '.dat', '.txt',
    '.spec', '.fits'.
    start_synth : starting wavelength where the observed spectrum is cut
    end_synth : ending wavelength where the observed spectrum is cut

    Output
    -----
    wave_obs : raw observed wavelength
    flux_obs : raw observed flux
    '''

    extension = ('.dat', '.txt', '.csv', '.spec', '.fits')
    if fname.endswith(extension):
        if (fname[-4:] == '.dat') or (fname[-4:] == '.txt'):
            with open(fname, 'r') as f:
                lines = (line for line in f if not line[0].isalpha())  # skip header
                wave, flux = np.loadtxt(lines, unpack=True, usecols=(0, 1))
        elif fname[-5:] == '.fits':
            hdulist = fits.open(fname)
            header = hdulist[0].header
            if 'PRODCATG' in header:
                # ESO Product
                if eso_fits(hdulist) is None:
                    wave_obs, flux_obs, delta_l = (None, None, None)
                    return wave_obs, flux_obs, delta_l
                else:
                    wave, flux = eso_fits(hdulist)
            elif 'CRVAL1' in header:
                # Only 1-D spectrum accepted.
                flux = hdulist[0].data  # flux data in the primary
                flux = np.array(flux, dtype=float)
                start_wave = header['CRVAL1']  # initial wavelenght
                # step = header['CD1_1'] # step in wavelenght
                step = header['CDELT1']  # increment per pixel
                n = len(flux)
                w = start_wave + step * n
                wave = np.linspace(start_wave, w, n, endpoint=False)
            else:
                print('Spectrum is not in acceptable fits format.')
                wave_obs, flux_obs, delta_l = (None, None, None)
                return wave_obs, flux_obs, delta_l
        elif fname[-4:] == '.csv':
            df = pd.read_csv(fname)
            flux = df.iloc[:, 1].values
            wave = df.iloc[:, 0].values
        # These types are produced by FASMA (fits format).
        elif fname[-5:] == '.spec':
            hdulist = fits.open(fname)
            x = hdulist[1].data
            flux = x['flux']
            wave = x['wavelength']
        # Cut observations to the intervals of the synthesis
        delta_l = wave[1] - wave[0]
        wave_obs = wave[
            np.where((wave >= float(start_synth)) & (wave <= float(end_synth)))
        ]
        flux_obs = flux[
            np.where((wave >= float(start_synth)) & (wave <= float(end_synth)))
        ]
    else:
        print('Spectrum is not in acceptable format. Convert to ascii or fits.')
        wave_obs, flux_obs, delta_l = (None, None, None)
    return wave_obs, flux_obs, delta_l

def read_obs_intervals(obs_fname, r, snr=None):
    '''Read only the spectral chunks from the observed spectrum and normalize
    the regions.
    Input
    -----
    fname : filename of the spectrum.
    r : ranges of wavelength intervals where the observed spectrum is cut
    (starting and ending wavelength)
    snr: signal-to-noise

    Output
    -----
    xobs : observed normalized wavelength
    yobs : observed normalized flux
    delta_l : wavelenghth spacing
    '''

    # Obtain the normalized spectrum for all regions
    spec = [local_norm(obs_fname, ri, snr) for ri in r]
    spec = np.array(spec, dtype=object)
    xobs = np.hstack(np.vstack(spec).T[0])
    yobs = np.hstack(np.vstack(spec).T[1])
    delta_l = spec[0][2]
    if any(i == 0 for i in yobs):
        print('Warning: Flux contains 0 values.')

    print('SNR: %s' % snr)
    return xobs, yobs, delta_l

def find_intervals(wave):
    """Find the wavelength intervals of a spectrum.
 
    Inside an interval the points are evenly spaced, so a jump larger than
    2.5 times the usual step marks the start of the next interval.
 
    Returns the start and end wavelength of each interval, and the jump size.
    """
    wave = np.sort(np.asarray(wave, dtype=float))
    step = np.median(np.diff(wave))
    jump = 2.5 * step
    new_start = np.where(np.diff(wave) > jump)[0]   # last point before each jump
    starts = np.append(wave[0], wave[new_start + 1])
    ends = np.append(wave[new_start], wave[-1])
    return starts, ends, jump
 
def join_intervals(wave, starts, offsets):
    """Move each point to its place on the joined axis.
 
    A point in interval i is shifted so that the interval begins at offsets[i].
    """
    wave = np.asarray(wave, dtype=float)
    i = np.searchsorted(starts, wave, side='right') - 1
    i = np.clip(i, 0, len(starts) - 1)
    return wave - starts[i] + offsets[i]
 
def real_wavelength(position, starts, ends, offsets, jump):
    """Inverse of join_intervals: from a position on the joined axis back to the
    real wavelength. Returns None for a position in the gap between intervals."""
    i = np.searchsorted(offsets, position, side='right') - 1
    i = min(max(i, 0), len(starts) - 1)
    wave = position - offsets[i] + starts[i]
    if wave > ends[i] + jump:
        return None
    return wave
 
def break_line(wave, flux, starts, offsets, jump):
    """Positions on the joined axis for a line plot, with NaN at the end of
    each interval so that matplotlib does not draw a line across the gaps."""
    order = np.argsort(wave)
    wave = np.asarray(wave, dtype=float)[order]
    flux = np.asarray(flux, dtype=float)[order]
    gaps = np.where(np.diff(wave) > jump)[0] + 1
    x = join_intervals(wave, starts, offsets)
    return np.insert(x, gaps, np.nan), np.insert(flux, gaps, np.nan)
 
def plot(xobs, yobs, xinit, yinit, xfinal, yfinal, res=False, star='HD105', excluded=None):
    """Plot the observed and synthetic spectra.
 
    The wavelength intervals are placed next to each other, so the empty
    wavelength range between them is left out. Thin grey lines separate the
    intervals. Tick labels and the cursor readout give the real wavelength.
 
    Input
    -----
    xobs, yobs : observed spectrum
    xinit, yinit : synthetic spectrum with the initial parameters
    xfinal, yfinal : synthetic spectrum with the final parameters
    res : plot the residuals (observed - final synthetic) x 10
    star : title of the plot
    excluded : (wavelength, flux) of the observed points removed by refine
    """
 
    if xobs is None and xinit is None:
        return
 
    # 1. Where each interval goes on the joined axis.
    #    The intervals come from the synthetic spectrum, which is evenly spaced.
    starts, ends, jump = find_intervals(xinit if xinit is not None else xobs)
    widths = ends - starts
    gap = 0.01 * widths.sum()                          # space between intervals
    offsets = np.append(0.0, np.cumsum(widths + gap)[:-1])
 
    def joined(wave):
        return join_intervals(wave, starts, offsets)
 
    # 2. Plot the spectra.
    fig, ax = plt.gcf(), plt.gca()
    if xobs is None:
        ax.plot(joined(xinit), yinit, '.', label='synthetic')
    else:
        # continuum level at 1.0, drawn only over the intervals
        ax.plot(*break_line(np.append(starts, ends), np.ones(2 * len(starts)), starts, offsets, jump),
                color='black')
        ax.plot(joined(xinit), yinit, '.', label='initial synthetic')
        ax.plot(*break_line(xobs, yobs, starts, offsets, jump), label='observed')
        if xfinal is not None:
            ax.plot(joined(xfinal), yfinal, '.', label='final synthetic')
        if res:
            model = InterpolatedUnivariateSpline(xfinal, yfinal, k=1)
            ax.plot(joined(xobs), (yobs - model(xobs)) * 10, '.', label='residuals x10')
 
        # points removed by refine, on the spectrum and on the residuals
        if excluded is not None and len(excluded[0]) > 0:
            xex, yex = np.asarray(excluded[0]), np.asarray(excluded[1])
            circles = dict(marker='o', ls='none', mfc='none', mec='black', mew=0.8, ms=5)
            ax.plot(joined(xex), yex, label='excluded by refine', **circles)
            if res:
                ax.plot(joined(xex), (yex - model(xex)) * 10, **circles)
 
    # 3. Grey lines between the intervals.
    for offset in offsets[1:]:
        ax.axvline(offset - gap / 2, color='0.7', lw=0.6, zorder=0)
 
    # 4. Ticks in real wavelength.
    def wavelength_label(position, _=None):
        wave = real_wavelength(position, starts, ends, offsets, jump)
        return '' if wave is None else '%.1f' % wave
 
    def update_ticks(ax):
        # Several intervals in view: a tick at the start of some of them (at most 8).
        # Zoomed into one or two: ordinary ticks, keeping those inside an interval.
        left, right = sorted(ax.get_xlim())
        in_view = offsets[(offsets >= left) & (offsets <= right)]
        if len(in_view) >= 3:
            ticks = in_view[::int(np.ceil(len(in_view) / 8.0))]
        else:
            ticks = matplotlib.ticker.MaxNLocator(6).tick_values(left, right)
            ticks = [t for t in ticks if left <= t <= right and wavelength_label(t) != '']
        ax.set_xticks(ticks)                           # all inside the view: limits unchanged
 
    ax.xaxis.set_major_formatter(plt.FuncFormatter(wavelength_label))
    ax.format_coord = lambda x, y: 'wavelength=%s  flux=%.4f' % (wavelength_label(x) or 'gap', y)
    update_ticks(ax)
    ax.callbacks.connect('xlim_changed', update_ticks)  # new ticks after zoom or pan
 
    ax.set_xlabel(r'Wavelength $\AA{}$ (intervals joined, gaps left out)')
    ax.set_ylabel('Normalized flux')
    ax.set_title(str(star))
    ax.legend(loc='best', frameon=False)
    plt.show()
    
def snr(fname, plot=False):
    '''Calculate SNR using for various intervals.
    Input
    ----
    fname : spectrum
    plot : plot snr fit

    Output
    -----
    snr : snr value averaged from the continuum intervals
    '''

    from PyAstronomy import pyasl

    def sub_snr(snr_region):
        '''Measure the SNR on a small interval
        Input
        -----
        interval : list
          Upper and lower limit on wavelength

        Output
        ------
        SNR : float
          The SNR in the small interval
        '''

        w1, w2 = snr_region
        wave_cut, flux_cut, l = read_observations(fname, w1, w2)
        if len(wave_cut) == 0:
            num_points = 0
        else:
            # Clean for cosmic rays
            med = np.median(flux_cut)
            sig = mad(flux_cut)
            flux_obs = np.where(flux_cut < (med + (sig * 3.0)), flux_cut, med)
            pol_fit = np.polyfit(wave_cut, flux_obs, 1)
            fit_line = np.poly1d(pol_fit)
            for i in range(5):
                condition = abs(flux_obs - fit_line(wave_cut)) < 3 * sig
                cont_points_wl = wave_cut[condition]
                cont_points_fl = flux_obs[condition]
            num_points = int(len(cont_points_fl) / 2.0)

        if num_points != 0:
            snrEstimate = pyasl.estimateSNR(
                cont_points_wl, cont_points_fl, num_points, deg=2, controlPlot=plot
            )
            return snrEstimate["SNR-Estimate"]
        else:
            return 0

    # These regions are relatively free from absorption.
    snr_regions = [
        # [5744, 5746],
        [6048, 6052],
        [6068, 6076],
        [6682, 6686],
        [6649, 6652],
        [6614, 6616],
        # [5438.5, 5440],
        # [5449.5, 5051],
        # [5458, 5459.25],
        # [5498.3, 5500],
        # [5541.5, 5542.5],
    ]

    snr = [sub_snr(snr_region) for snr_region in snr_regions]
    snr = np.median(snr)
    snr = int(snr)
    if snr == 0:
        return None
    else:
        return snr
