#!/usr/bin/python
from __future__ import division
from periodictable import elements
from functools import lru_cache
from scipy.interpolate import griddata, LinearNDInterpolator
import numpy as np
import gzip
from .solar_abundance import solar
from .utils import GetModels

@lru_cache(maxsize=256)
def _read_model_cached(fname):
    with gzip.open(fname, 'rt') as f:
        data = f.readlines()
    model = np.loadtxt(data[23:-2])
    model.setflags(write=False)  # shared between calls: keep it read-only
    return model

def read_model(fname):
    '''Read the KURUCZ model atmosphere.

    Each grid file is decompressed and parsed only once per session: a
    minimisation asks for the same 8-16 grid models hundreds of times.
    The returned array is shared and read-only; copy it before changing it.

    Input
    -----
    fname : str
      The gz file of the model atmosphere.

    Output
    ------
    model : ndarray
      The correct atmosphere, the columns and tauross in a tuple
    '''
    return _read_model_cached(fname)

def solar_abundance(element):
    '''For a given atomic number, return solar abundance from Asplund et al. 2009.

    Input
    -----
    element : str
      The name of an element

    Output
    ------
    index : int
      The atomic number of the element
    abundance : float
      The solar abundance of the atom in dex
    '''
    abundance = solar.get(element, None)
    if abundance is None:
        return None, None
    index = elements.symbol(element).number
    return index, abundance

def _interpolate_grid(params, atmtype):
    '''Linear interpolation in the grid of model atmospheres (Kurucz or MARCS).

    The original code called scipy.interpolate.griddata once per layer and per
    column (~430 calls), and every call rebuilt the same Delaunay triangulation
    of the grid points. griddata(method='linear') is LinearNDInterpolator, so
    here the triangulation is built once and all layers and columns are
    interpolated together; the result is the same.

    Input
    -----
    params : list
      Teff, logg, [Fe/H], vt. The first three are updated in place with the
      values used for the interpolation (as before).
    atmtype : str
      'apogee_kurucz' or 'marcs'

    Output
    ------
    newatm : ndarray
      The interpolated atmosphere (6 columns + microturbulence), or False if
      the grid models were not found.
    '''
    m = GetModels(params[0], params[1], params[2], atmtype=atmtype)
    mdict = m.getmodels()
    if mdict is False:
        return False

    params[0] = mdict['teff'][0]
    params[1] = mdict['logg'][0]
    params[2] = mdict['feh'][0]
    teff, logg, feh = mdict['teff'], mdict['logg'], mdict['feh']

    # Grid axes that are interpolated. For MARCS, a missing neighbour in logg
    # or [Fe/H] leaves a single value on that axis, which is then dropped
    # (as in the original interpolator_marcs).
    axes = [teff, logg, feh]
    if atmtype == 'marcs':
        if len(logg[1]) == 1:
            print('Fewer models for logg')
            axes = [teff, feh]
        elif len(feh[1]) == 1:
            print('Fewer models for metallicity')
            axes = [teff, logg]
    # Same order as the models list: Teff outer, then logg, then [Fe/H]
    grids = np.meshgrid(*[np.asarray(ax[1], dtype=float) for ax in axes], indexing='ij')
    gridpoints = np.column_stack([g.ravel() for g in grids])
    point = np.array([[ax[0] for ax in axes]], dtype=float)

    models = [read_model(mname) for mname in mdict['models']]
    nlayers = min(model.shape[0] for model in models)
    values = np.stack([model[:nlayers, :6] for model in models])  # (nmodels, nlayers, 6)

    interp = LinearNDInterpolator(gridpoints, values.reshape(len(models), -1), rescale=True)
    newatm = interp(point).reshape(nlayers, 6)
    if np.isnan(newatm).any():
        raise ValueError(
            'The interpolated %s atmosphere contains NaN at Teff=%s, logg=%s, [Fe/H]=%s.'
            % (atmtype, params[0], params[1], params[2])
        )

    vt_array = np.zeros(nlayers) + params[-1] * 1e5
    return np.hstack((newatm, vt_array[:, np.newaxis]))

def interpolator_kurucz(params, atmtype='apogee_kurucz'):
    '''Interpolation for Kurucz model atmospheres.
    Input
    -----
    params : ndarray
      Stellar parameters for the Interpolation.

    Output
    ------
    newatm : ndarray
      The interpolated atmosphere, the columns and tauross in a tuple
    '''
    return _interpolate_grid(params, atmtype)

def interpolator_marcs(params, atmtype='marcs'):
    '''Interpolation for MARCS model atmospheres.
    Input
    -----
    params : ndarray
      Stellar parameters for the Interpolation.

    Output
    ------
    newatm : ndarray
      The interpolated atmosphere, the columns and tauross in a tuple
    '''
    return _interpolate_grid(params, atmtype)

def interpolator_marcs_(params, fesun=7.45, microlim=3.0):
    '''Interpolation for marcs models. The function is taken from STEPAR
    (Tabernero et al. 2019) to deal the gaps in the grid.
    Input
    -----
    params : ndarray
      Stellar parameters for the Interpolation.

    Output
    ------
    newatm : ndarray
      The interpolated atmosphere, the columns and tauross in a tuple
    '''

    import _pickle as pic
    import os

    cwd = os.path.dirname(os.path.abspath(__file__))
    fname = cwd + '/models/marcs/MARCS1M.bin'
    if not os.path.isfile(fname):
        return False

    with open(fname, "rb") as gridMODS:
        tmod = pic.load(gridMODS)
        gmod = pic.load(gridMODS)
        mmod = pic.load(gridMODS)
        ltaumod = pic.load(gridMODS)
        Temod = pic.load(gridMODS)
        lpgmod = pic.load(gridMODS)
        lpemod = pic.load(gridMODS)
        rhoxmod = pic.load(gridMODS)
        kmod = pic.load(gridMODS)

    x = list(params)
    Teff = int(x[0])
    logg = np.round(x[1], 2)
    metal = np.round(x[2], 2)
    micro = np.round(x[3], 2)
    sel = np.where((np.abs(tmod - Teff) <= 251.0) & (np.abs(mmod - metal) <= 0.251) & (np.abs(gmod - logg) <= 0.5))
    lT = np.shape(tmod[sel])[0]
    lm = np.shape(mmod[sel])[0]
    lg = np.shape(gmod[sel])[0]
    if micro > microlim:
        micro = microlim

    if lT > 1 and lm > 1 and lg > 1 and micro <= microlim and micro >= 0.0:
        dT = max(tmod[sel]) - min(tmod[sel])
        dg = max(gmod[sel]) - min(gmod[sel])
        dm = max(mmod[sel]) - min(mmod[sel])
        testt = (min(tmod[sel]) <= Teff) and (max(tmod[sel]) >= Teff) and dT > 0.0
        testg = (min(gmod[sel]) <= logg) and (max(gmod[sel]) >= logg) and dg > 0.0
        testm = (min(mmod[sel]) <= metal) and (max(mmod[sel]) >= metal) and dm > 0.0
        if testt and testm and testg:
            testint = True
        else:
            testint = False
    else:
        testint = False
    if testint:

        teint = griddata((tmod[sel], gmod[sel], mmod[sel]), Temod[sel], (Teff, logg, metal), method='linear', fill_value=np.nan, rescale=True)
        if np.isfinite(teint[0]):
            lpgint = griddata((tmod[sel], gmod[sel], mmod[sel]), lpgmod[sel], (Teff, logg, metal), method='linear', fill_value=np.nan, rescale=True)
            lpeint = griddata((tmod[sel], gmod[sel], mmod[sel]), lpemod[sel], (Teff, logg, metal), method='linear', fill_value=np.nan, rescale=True)
            rhoxint = griddata((tmod[sel], gmod[sel], mmod[sel]), rhoxmod[sel], (Teff, logg, metal), method='linear', fill_value=np.nan, rescale=True)
            kint = griddata((tmod[sel], gmod[sel], mmod[sel]), kmod[sel], (Teff, logg, metal), method='linear', fill_value=np.nan, rescale=True)
            nlayers = len(kint)
            newatm = []
            for i in range(nlayers):
                newatm.append([rhoxint[i], teint[i], 10.0 ** lpgint[i], 10.0 ** lpeint[i], kint[i], ])
            newatm = np.array(newatm)
            vt_array = np.zeros(nlayers) + params[-1] * 1e5
            newatm = np.hstack((newatm, vt_array[:, np.newaxis]))
            return newatm
        else:
            print('There is a problem in the interpolation')
            return False
    else:
        return False

def interpolator(params, abund=0.0, elem=False, save=True, atmtype='apogee_kurucz', result=None):
    '''Function to connect all. For a given set of params, return a model atmosphere.

    Input
    -----
    params : list of length 3
      Teff, logg, [Fe/H].
    abund : float
      abundance of a given element to added in the atmosphere.
    element : float
      any element to change abundance in the atmosphere.
    save : bool
      Whether the new atmosphere should be saved. Default is True.
    atmtype : str
      The atmosphere models being used. Default is apogee_kurucz.
    result : bool
      return the new atmosphere. Default is False.

    Output
    ------
    newatm : ndarray
      New interpolated atmosphere.
    '''

    params = list(params)
    if atmtype == 'marcs':
        # newatm = interpolator_marcs(params, fesun=7.41, microlim=3.0)
        newatm = interpolator_marcs(params, atmtype=atmtype)
    elif atmtype == 'apogee_kurucz':
        newatm = interpolator_kurucz(params, atmtype=atmtype)
    else:
        raise NameError('Could not find model atmosphere: ', atmtype)

    if newatm is False:
        raise NameError('Could not find model atmosphere: ', atmtype)
    if save:
        save_model(newatm, params, abund=abund, elem=elem, type=atmtype)
    if result:
        return newatm, params

def save_model(model, params, abund=0.0, elem=False, type='apogee_kurucz', fout='out.atm'):
    '''Save the model atmosphere in the right format.

    Input
    -----
    model : ndarray
      The interpolated model atmosphere.
    params : list
      Teff, logg, [M/H], vt of the interpolated atmosphere.
    abund : float
      abundance of a given element to added in the atmosphere.
    element : float
      any element to change abundance in the atmosphere.
    type : str
      Type of atmospheric parameters. Default is apogee_kurucz
    fout : str
      Name of the saved atmosphere. Default is out.atm

    Output
    ------
    Saved atmospheric model in file.
    '''

    teff, logg, feh, vt = params
    if type in ['apogee_kurucz', 'marcs']:
        # The name in the header shows the format of the model not the type.
        header = (
            'KURUCZ\n'
            'Teff= %i   log g= %.2f\n'
            'NTAU        %i' % (teff, logg, model.shape[0])
        )

    if elem:
        # Get atomic number and solar abundance, only one element per time.
        num, solabund = solar_abundance(elem)
        num_fe, solabund_fe = solar_abundance('Fe')
        footer = (
            '    %.3e\n'
            'NATOMS     2  %.2f\n'
            '      26.0    %.2f\n'
            '      %.1f    %.2f\n'
            'NMOL      19\n'
            '      606.0    106.0    607.0    608.0    107.0    108.0    112.0  707.0\n'
            '       708.0    808.0     12.1  60808.0  10108.0    101.0     6.1    7.1\n'
            '         8.1    822.0     22.1'
            % (vt * 1e5, feh, solabund_fe + feh, num, solabund + abund)
        )

    else:
        num_fe, solabund_fe = solar_abundance('Fe')
        num_li, solabund_li = solar_abundance('Li')
        num_be, solabund_be = solar_abundance('Be')
        num_c, solabund_c = solar_abundance('C')
        num_n, solabund_n = solar_abundance('N')
        num_o, solabund_o = solar_abundance('O')
        num_na, solabund_na = solar_abundance('Na')
        num_mg, solabund_mg = solar_abundance('Mg')
        num_al, solabund_al = solar_abundance('Al')
        num_si, solabund_si = solar_abundance('Si')
        num_cl, solabund_cl = solar_abundance('Cl')
        num_ar, solabund_ar = solar_abundance('Ar')
        num_ca, solabund_ca = solar_abundance('Ca')
        num_ti, solabund_ti = solar_abundance('Ti')
        num_cr, solabund_cr = solar_abundance('Cr')
        num_mn, solabund_mn = solar_abundance('Mn')
        num_co, solabund_co = solar_abundance('Co')
        num_ni, solabund_ni = solar_abundance('Ni')
        num_ba, solabund_ba = solar_abundance('Ba')
        footer = (
            '    %.3e\n'
            'NATOMS     19  %.2f\n'
            '      26.0    %.2f\n'
            '      3.0    %.2f\n'
            '      4.0    %.2f\n'
            '      6.0    %.2f\n'
            '      7.0    %.2f\n'
            '      8.0    %.2f\n'
            '      11.0    %.2f\n'
            '      12.0    %.2f\n'
            '      13.0    %.2f\n'
            '      14.0    %.2f\n'
            '      17.0    %.2f\n'
            '      18.0    %.2f\n'
            '      20.0    %.2f\n'
            '      22.0    %.2f\n'
            '      24.0    %.2f\n'
            '      25.0    %.2f\n'
            '      27.0    %.2f\n'
            '      28.0    %.2f\n'
            '      56.1    %.2f\n'
            'NMOL      19\n'
            '      606.0    106.0    607.0    608.0    107.0    108.0    112.0  707.0\n'
            '       708.0    808.0     12.1  60808.0  10108.0    101.0     6.1    7.1\n'
            '         8.1    822.0     22.1' % (vt * 1e5, feh, solabund_fe + feh, 
            solabund_li + feh, solabund_be + feh, 
            solabund_c + feh, solabund_n + feh, solabund_o + feh, solabund_na + feh, solabund_mg + feh,
            solabund_al + feh, solabund_si + feh, solabund_cl + feh, solabund_ar + feh,
            solabund_ca + feh, solabund_ti + feh, solabund_cr + feh, solabund_mn + feh,
            solabund_co + feh, solabund_ni + feh, solabund_ba + feh)
        )


        # footer = (
        #     '    %.3e\n'
        #     'NATOMS     1  %.2f\n'
        #     '      26.0    %.2f\n'
        #     'NMOL      19\n'
        #     '      606.0    106.0    607.0    608.0    107.0    108.0    112.0  707.0\n'
        #     '       708.0    808.0     12.1  60808.0  10108.0    101.0     6.1    7.1\n'
        #     '         8.1    822.0     22.1' % (vt * 1e5, feh, solabund_fe + feh)
        # )

    _fmt = ('%15.8E', '%8.1f', '%.3E', '%.3E', '%.3E', '%.3E', '%.3E')
    while model.shape[1] < len(_fmt):
        model = np.column_stack((model, np.zeros_like(model[:, 0])))
    np.savetxt(
        fout, model, header=header, footer=footer, comments='', delimiter=' ', fmt=_fmt
    )
