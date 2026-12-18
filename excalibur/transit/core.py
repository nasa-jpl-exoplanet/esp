'''transit core ds'''

# Heritage code shame:
# pylint: disable=duplicate-code
# pylint: disable=invalid-name
# pylint: disable=too-many-arguments,too-many-branches,too-many-instance-attributes,too-many-lines,too-many-locals,too-many-nested-blocks,too-many-positional-arguments,too-many-statements
# GMR: I m out of juice for that
# pylint: disable=cell-var-from-loop
# these should all be fixed now (as in cerberus)
# abstract-method,arguments-differ,arguments-renamed

# -- IMPORTS -- ------------------------------------------------------
import dawgie
import dawgie.context

import excalibur
import excalibur.data.core as datcore
import excalibur.system.core as syscore
import excalibur.util.cerberus as crbutil
import excalibur.util.monkey_patch  # side effects # noqa: F401 # pylint: disable=unused-import
from excalibur.util import elca, nerdclub
from excalibur.util import time as tm
from excalibur.util.plotters import (
    save_plot_tosv,
    save_plot_myfit,
    plot_residual_fft,
    add_scale_height_labels,
)
from excalibur.transit.plotters import (
    simplecorner,
    postpriors,
    lightcurves,
)
from excalibur.transit.fmcontext import dctxupdt


import copy
import corner
import logging
import random
import lmfit as lm
import matplotlib as mpl
import matplotlib.pyplot as plt
import sys
from ultranest import ReactiveNestedSampler  # GMR:? SPITZER?

import pymc
import pytensor.graph as tnsrgraph
import pytensor.tensor as tnsr

from scipy.optimize import least_squares, brentq
import scipy.constants as cst
from scipy.signal import savgol_filter
from scipy.stats import gaussian_kde
from scipy.interpolate import RectBivariateSpline

import numpy as np

try:
    import astropy.constants
    import astropy.units
    from astropy.modeling.models import BlackBody

    pass
except ImportError:
    from astropy.modeling.blackbody import blackbody_lambda as BlackBody

    pass

# LDTK
# We should get rid of the imports + the parts of the code that are still calling this
from ldtk import LDPSetCreator, BoxcarFilter
from ldtk.ldmodel import LinearModel, QuadraticModel, NonlinearModel

# LADY OF THE LAKE
import os

stllib = os.path.join(excalibur.context['data_dir'], 'MPS-ATLAS')
LETHE_dir = os.path.join(excalibur.context['data_dir'], 'LETHE')

log = logging.getLogger(__name__)
pymclog = logging.getLogger('pymc')
pymclog.setLevel(logging.ERROR)

dctxt = None
ctxt = None
ssc = syscore.ssconstants()


# GMR: Gregoire s legacy
def LogLikelihood(inputs):
    '''
    GMR: User defined loglikelihood
    We stick to the proper definition of it
    '''

    # FLAT NODES
    if 'JWST' in ctxt.observatory:
        newnodes = inputs
        pass
    else:
        newnodes = []
        newindex = 0
        for ns in ctxt.nodeshape:
            if ns > 1:
                newnodes.append(inputs[newindex : newindex + ns])
                pass
            else:
                newnodes.append(inputs[newindex])
                pass
            newindex += ns
            pass
        pass
    if 'whitelight' in ctxt.modelwrapper:
        ForwardModel = orbital(*newnodes)
        pass
    elif 'spectrum' in ctxt.modelwrapper:
        ForwardModel = lcmodel(*newnodes)
        pass
    else:
        ForwardModel = None
        pass
    # Norm = np.log(np.sqrt(2e0 * np.pi)) - np.log(ctxt.mcmcsig)
    Norm = np.log(2e0 * np.pi * np.array(ctxt.mcmcsig))
    # OMG CI STYLE BELOW
    out = (
        -(
            (
                (np.array(ctxt.mcmcdat) - np.array(ForwardModel))
                / np.array(ctxt.mcmcsig)
            )
            ** 2
        )
        / 2e0
        - Norm
    )

    return out


class TensorShell(tnsrgraph.Op):
    '''
    GMR: Tensor Shell for custom models
    Do not touch the name of the methods
    GB: R_op and grad definitions added to avoid abstract-method pylint error
    '''

    def make_node(self, *nodes) -> tnsrgraph.Apply:
        inputs = [tnsr.as_tensor(n) for n in nodes[0]]
        outputs = [tnsr.vector()]
        return tnsrgraph.Apply(self, inputs, outputs)

    def R_op(self, *_args, **_keywords):
        raise NotImplementedError('not expecting this method to be used')

    def grad(self, *_args, **_keywords):
        raise NotImplementedError('not expecting this method to be used')

    def perform(
        self,
        node: tnsrgraph.Apply,
        inputs: list[np.ndarray],
        output_storage: list[list[None]],
    ) -> None:
        output_storage[0][0] = np.asarray(LogLikelihood(inputs))
        return

    pass


def truanderie(params, x, data=None, weights=None):
    '''
    GMR: Do not use
    '''
    _ = x  # CI
    imlist = ['IM0', 'IM1', 'IM2', 'IM3']
    model = tldlc(
        abs(ctxt.allz),
        float(params['rprs'].value),
        g1=ctxt.lclds[0],
        g2=ctxt.lclds[1],
        g3=ctxt.lclds[2],
        g4=ctxt.lclds[3],
        g5=ctxt.lclds[4],
        g6=ctxt.lclds[5],
        g7=ctxt.lclds[6],
        g8=ctxt.lclds[7],
    ) * orbitalim(ctxt.time, [params[n].value for n in imlist])
    if data is None:
        return model
    if weights is None:
        return data - model
    return (data - model) / weights


# ----------------- --------------------------------------------------
# -- NORMALIZATION -- ------------------------------------------------
def normversion():
    '''
    1.1.5: add hstbreath parameters to SV
    1.1.6: add timing parameter start model
    1.1.7: new sigma clip for spitzer
    1.1.8: added jwst filter
    1.1.9: NIRSPEC
    1.1.10: JWST Template per visit and speed things up by a factor of 100
    1.1.11: Carry per-visit electron counts for photon-noise estimates
    '''
    return dawgie.VERSION(1, 1, 11)


def norm_jwst(cal, tme, fin, ext, out, selftype, verbose=False, test=None):
    '''
    GMR:JWST spectra normalization
    [I]:cal:[DICT]:data.calibration SV as dict
    [I]:tme:[DICT]:data.timing SV as dict
    [I]:fin:[DICT]:system.finalize SV as dict
    [I]:ext:[STR]:SV extension i.e. 'JWST-NIRSPEC-NRS-F290LP-G395H'
    [I/O]:out:[SV]:NormSV() see states.py
          out['data'][p]:[DICT]:output/planet
          out['data'][p]['visits'][det]:[STR]:visit number/detector
          out['data'][p]['nspec'][det][v]:[ARRAY]:normalized spectrum/detector/visit
          out['data'][p]['wave'][det][v]:[ARRAY]:wavelengths/detector/visit
          out['data'][p]['z'][det][v]:[ARRAY]:separation/detector/visit
          out['data'][p]['time'][det][v]:[ARRAY]:time/detector/visit
          out['data'][p]['phase'][det][v]:[ARRAY]:phase/detector/visit
          out['data'][p]['wavet'][det][v]:[ARRAY]:template wavelength/detector/visit
          out['data'][p]['template'][det][v]:[ARRAY]:template/detector/visit
    [I]:selftype:[STR]:'transit' or 'eclipse'
    [OPT]:verbose:[BOOL]:plots
    [OPT]:test:[INT]:array truncation max index for tests
    '''
    normed = False
    if test is not None:
        cal['data']['SPECTRUM'] = cal['data']['SPECTRUM'][:test]
        cal['data']['WAVE'] = cal['data']['WAVE'][:test]
        cal['data']['DET'] = cal['data']['DET'][:test]
        cal['data']['IGNORED'] = cal['data']['IGNORED'][:test]
        pass
    priors = fin['priors'].copy()
    spectra = np.array(cal['data']['SPECTRUM'])
    wave = np.array(cal['data']['WAVE'])

    wavetemplate = []
    for thisdet in np.unique(cal['data']['DET']):
        if verbose:
            log.info('>-- %s', thisdet)
            pass
        select = np.array([d in [thisdet] for d in cal['data']['DET']])
        wavetemplate.append(np.mean(wave[select], axis=0))
        pass

    events = [
        pnet
        for pnet in tme['data'].keys()
        if (pnet in priors.keys()) and tme['data'][pnet][selftype]
    ]

    for p in events:
        if test is not None:
            tme['data'][p]['z'] = tme['data'][p]['z'][:test]
            tme['data'][p]['visits'] = tme['data'][p]['visits'][:test]
            tme['data'][p]['time'] = tme['data'][p]['time'][:test]
            tme['data'][p]['phase'] = tme['data'][p]['phase'][:test]
        # Selection of the transit within a visit
        # A time is selected if it is far up to 2 times
        # the transit duration from the time of mid-transit
        tmjd = priors[p]['t0']
        if tmjd > 2400000.5:
            tmjd -= 2400000.5
            pass
        timeredo = tme['data'][p]['time']
        t_min = np.min(timeredo)
        t_max = np.max(timeredo)
        k_min = int(np.ceil((t_min - tmjd) / priors[p]['period']))
        k_max = int(np.floor((t_max - tmjd) / priors[p]['period']))
        transit_times = tmjd + np.arange(k_min, k_max + 1) * priors[p]['period']
        diffs = np.abs(timeredo[:, np.newaxis] - transit_times[np.newaxis, :])
        select_transit = np.any(
            diffs <= 2.0 * priors[p]['trandur'] / 24.0, axis=1
        )
        if verbose:
            log.info('>-- Planet: %s', p)
            pass
        out['data'][p] = {}
        visp = tme['data'][p]['visits']
        visp_transit = tme['data'][p]['transit']
        rp = priors[p]['rp'] / priors['R*'] * ssc['Rjup/Rsun']
        # TEMPLATES
        allwavet = {}
        alltemplates = {}
        allvisits = {}
        for thisdet in np.unique(cal['data']['DET']):
            alltemplates[thisdet] = {}
            allwavet[thisdet] = {}
            allvisits[thisdet] = {}
            seldet = np.array([d in [thisdet] for d in cal['data']['DET']])
            for thisvis in visp_transit:
                strvis = str(int(thisvis))
                selvis = visp == thisvis
                zdetvis = tme['data'][p]['z'][select_transit & seldet & selvis]
                if len(zdetvis):
                    neg = np.min(zdetvis) < 0
                    pos = np.max(zdetvis) > 0
                    intransit = np.sum(abs(zdetvis) < 1.0) > 3
                    if neg and pos and intransit:
                        orderme = np.argsort(
                            tme['data'][p]['time'][
                                select_transit & seldet & selvis
                            ]
                        )
                        dt = np.diff(
                            tme['data'][p]['time'][
                                select_transit & seldet & selvis
                            ][orderme]
                        )
                        # Multi observations per visit
                        indexes = [
                            i
                            for i, val in enumerate(dt)
                            if val > 1e1 * np.median(dt)
                        ]
                        if len(indexes):
                            for _, index in enumerate(indexes):
                                if np.all(zdetvis[orderme][: index + 1] < 0):
                                    nanme = np.arange(orderme.size) < index + 1
                                    pass
                                elif np.all(zdetvis[orderme][index + 1 :] > 0):
                                    nanme = np.arange(orderme.size) > index
                                    pass
                                else:
                                    nanme = np.array([False] * len(zdetvis))
                                    pass
                                znan = zdetvis[orderme]
                                znan[nanme] = np.nan
                                zdetvis[orderme] = znan
                                pass
                        oot = np.abs(zdetvis) > (1e0 + 2e0 * rp)
                        wavet, template = scube(
                            spectra[select_transit & seldet & selvis][oot],
                            wave[select_transit & seldet & selvis][oot],
                            name=thisdet + ' [' + strvis + ']',
                            verbose=False,
                        )
                        alltemplates[thisdet][strvis] = np.array(template)
                        allwavet[thisdet][strvis] = np.array(wavet)
                        allvisits[thisdet][strvis] = np.isfinite(zdetvis)
                        pass
                    pass
                elif verbose:
                    log.warning(
                        "tknot or transit duration mismatch for %s, %s",
                        thisdet,
                        thisvis,
                    )
                    pass
                pass
            if verbose:
                plt.figure(figsize=(12, 9))
                for thisvis in allvisits.get(thisdet, []):
                    plt.plot(
                        allwavet[thisdet][thisvis],
                        alltemplates[thisdet][thisvis],
                        '.',
                        label=thisvis,
                    )
                    pass
                plt.ylabel('[DN]', fontsize=20)
                plt.xlabel(r'Wavelength [$\mu$m]', fontsize=20)
                plt.legend(fontsize=18)
                plt.tick_params(labelsize=18)
                plt.show()
                pass
            pass
        # NORM
        allnorms = {}
        allcounts = {}
        allnwaves = {}
        allz = {}
        allt = {}
        allp = {}
        argsdict = {
            'progbar': verbose,
            'progsizemax': 35,
            'lbllen': 20,
            'proginprompt': True,
        }
        for thisdet, _ in allvisits.items():
            allnorms[thisdet] = {}
            allcounts[thisdet] = {}
            allnwaves[thisdet] = {}
            allz[thisdet] = {}
            allt[thisdet] = {}
            allp[thisdet] = {}
            seldet = np.array([d in [thisdet] for d in cal['data']['DET']])
            for thisvis in allvisits[thisdet]:
                name = thisdet + ' [' + thisvis + ']'
                selvis = visp == int(thisvis)
                valid = allvisits[thisdet][thisvis]
                divideme = (
                    np.nan * wave[select_transit & seldet & selvis][valid][0]
                )
                progbar = nerdclub.Progressbar(
                    argsdict, '>-- NORM ' + name, divideme
                )
                for idiv, _ in enumerate(divideme):
                    # GMR: Assumes subpixel pointing stability during the whole transit
                    thiswave = wave[select_transit & seldet & selvis][valid][0][
                        idiv
                    ]
                    if np.isfinite(thiswave):
                        thisdiff = np.abs(allwavet[thisdet][thisvis] - thiswave)
                        itemp = list(thisdiff).index(np.nanmin(thisdiff))
                        divideme[idiv] = alltemplates[thisdet][thisvis][itemp]
                        pass
                    progbar.update()
                    pass
                progbar.close()
                allnorms[thisdet][thisvis] = (
                    np.array(spectra[select_transit & seldet & selvis][valid])
                    / divideme
                )
                detector_counts = cal['data']['PHOTON_NOISE'][thisdet][
                    'electron_count'
                ]
                detector_counts = detector_counts[: np.count_nonzero(seldet)]
                allcounts[thisdet][thisvis] = detector_counts[
                    (select_transit & selvis)[seldet]
                ][valid]
                allnwaves[thisdet][thisvis] = wave[
                    select_transit & seldet & selvis
                ][valid]
                allz[thisdet][thisvis] = tme['data'][p]['z'][
                    select_transit & seldet & selvis
                ][valid]
                allt[thisdet][thisvis] = tme['data'][p]['time'][
                    select_transit & seldet & selvis
                ][valid]
                allp[thisdet][thisvis] = tme['data'][p]['phase'][
                    select_transit & seldet & selvis
                ][valid]
                # if verbose:
                #    plt.figure(figsize=(12, 9))
                #    plt.title(name, fontsize=20)
                #    for w, s in zip(
                #        allnwaves[thisdet][thisvis], allnorms[thisdet][thisvis]
                #    ):
                #        plt.plot(w, s)
                #        pass
                #    plt.xlabel(r'Wavelength [$\mu$m]', fontsize=20)
                #    plt.tick_params(labelsize=18)
                #    plt.show()
                #    pass
                if verbose:
                    viewdata = allnorms[thisdet][thisvis]
                    _ = plt.figure(figsize=(12, 9))
                    plt.imshow(viewdata.T, interpolation='none', aspect='auto')
                    plt.clim(
                        1.0 - 1e-2 * priors[p]['trandepth'],
                        1.0 + 1e-2 * priors[p]['trandepth'],
                    )
                    cbar = plt.colorbar()
                    cbar.ax.tick_params(labelsize=18)
                    plt.tick_params(labelsize=18)
                    plt.show()
                    pass
                pass
            pass
        out['data'][p]['visits'] = allvisits
        out['data'][p]['nspec'] = allnorms
        out['data'][p]['electron_count'] = allcounts
        out['data'][p]['wave'] = allnwaves
        out['data'][p]['z'] = allz
        out['data'][p]['time'] = allt
        out['data'][p]['phase'] = allp
        out['data'][p]['wavet'] = allwavet
        out['data'][p]['template'] = alltemplates
        pass
    _ = ext
    out['STATUS'].append(True)
    normed = True
    return normed


def norm(cal, tme, fin, ext, out, selftype, verbose=False):
    '''
    G. ROUDIER: Out of transit data normalization
    '''
    normed = False
    priors = fin['priors'].copy()
    spectra = cal['data']['SPECTRUM']
    wave = cal['data']['WAVE']
    time = np.array(cal['data']['TIME'])
    disp = np.array(cal['data']['DISPERSION'])
    scanlen = np.array(cal['data']['SCANLENGTH'])
    vrange = cal['data']['VRANGE']
    arcsec2pix = datcore.dps(ext)
    scanlen = np.floor(scanlen / arcsec2pix)
    events = [
        pnet
        for pnet in tme['data'].keys()
        if (pnet in priors.keys()) and tme['data'][pnet][selftype]
    ]
    for p in events:
        log.info('>-- Planet: %s', p)
        out['data'][p] = {}
        rpors = priors[p]['rp'] / priors['R*'] * ssc['Rjup/Rsun']
        mttref = priors[p]['t0']
        if mttref > 2400000.5:
            mttref -= 2400000.5
        ignore = np.array(tme['data'][p]['ignore']) | np.array(
            cal['data']['IGNORED']
        )
        orbits = tme['data'][p]['orbits']
        dvisits = tme['data'][p]['dvisits']
        visits = tme['data'][p]['visits']
        phase = tme['data'][p]['phase']
        z = tme['data'][p]['z']

        # calculate z and phase over an orbit
        #  interpolate in this grid to get the phase defining the transit start/stop
        # print('keys',tme['data'][p].keys())  # no 'time'!
        smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
        tmjd = priors[p]['t0']
        if tmjd > 2400000.5:
            tmjd -= 2400000.5
            pass
        timeredo = np.linspace(0, priors[p]['period'], 1000)
        zredo, phaseredo = tm.time2z(
            timeredo,
            priors[p]['inc'],
            tmjd,
            smaors,
            priors[p]['period'],
            priors[p]['ecc'],
        )
        select = (phaseredo < 0.25) & (phaseredo > -0.25)
        ordered = np.argsort(phaseredo[select])
        if selftype in ['eclipse']:
            phaseredo = phaseredo % 1
            select = (phaseredo > 0.25) & (phaseredo < 0.75)
            ordered = np.argsort(phaseredo[select])[
                ::-1
            ]  # reversed order for eclipse
        # figure out the phase corresponding to z = 1+rp,1-rp OOT limits
        intransit_phase_min = np.interp(
            -1 - rpors, zredo[select][ordered], phaseredo[select][ordered]
        )
        intransit_phase_max = np.interp(
            1 + rpors, zredo[select][ordered], phaseredo[select][ordered]
        )

        zoot = z.copy()
        out['data'][p]['vrange'] = vrange
        out['data'][p]['visits'] = []
        out['data'][p]['dvisnum'] = []
        out['data'][p]['nspec'] = []
        out['data'][p]['wave'] = []
        out['data'][p]['time'] = []
        out['data'][p]['orbits'] = []
        out['data'][p]['dispersion'] = []
        out['data'][p]['z'] = []
        out['data'][p]['phase'] = []
        out['data'][p]['wavet'] = []
        out['data'][p]['photnoise'] = []
        out['data'][p]['trial'] = []
        out['data'][p]['vignore'] = []
        out['data'][p]['stdns'] = []
        out['data'][p]['hstbreath'] = []

        singlevisit = False
        svnkey = 'svn' + selftype
        if len(tme['data'][p][svnkey]) == 1:
            singlevisit = True
            log.info('--< Single Visit Observation')
            pass
        for v in tme['data'][p][svnkey]:  # SINGLE SCAN NUMBERING
            selv = (visits == v) & ~ignore
            if selftype in ['transit', 'phasecurve']:
                select = (phase[selv] > 0.25) | (phase[selv] < -0.25)
                vzoot = zoot[selv]
                vzoot[select] = np.nan
                zoot[selv] = vzoot
                pass
            if selftype in ['eclipse']:
                vzoot = zoot[selv]
                select = (phase[selv] < 0.25) & (phase[selv] > -0.25)
                vzoot[select] = np.nan
                zoot[selv] = vzoot
                pass
            selv = selv & np.isfinite(zoot)
            if True in selv:
                firstorb = int(np.min(orbits[selv]))
            else:
                firstorb = int(1)
            # ORBIT SELECTION FOR HST BREATHING MODEL ------------------------------------
            #  ootminus is the orbits before transit
            #  inorb is the orbits during transit
            #  ootplus is the orbits after transit
            # Note that these categories can overlap -
            #   ootplus/ootminus are based on the median, but inorb is for any points
            ootplus = []
            ootpv = []
            ootminus = []
            ootmv = []
            inorb = []
            for o in set(orbits[selv]):
                zorb = zoot[selv][orbits[selv] == o]
                medzorb = np.nanmedian(zorb)
                if (medzorb > 0) and (np.nanmin(zorb) > (1e0 + rpors)):
                    ootplus.append(o)
                    ootpv.append(medzorb)
                    pass
                elif medzorb < -(1e0 + rpors):
                    ootminus.append(o)
                    ootmv.append(medzorb)
                    pass
                if np.any(abs(zorb) < (1e0 + rpors)):
                    inorb.append(int(o))
                pass
            if verbose:
                print(' orbits before transit:', ootminus, ootmv)
                print(' orbits after transit: ', ootplus, ootpv)
                print(' orbits in transit:', inorb)

            # this reorders the orders
            ootplus = np.array(ootplus)
            ootpv = np.array(ootpv)
            selord = np.argsort(abs(ootplus - np.mean(inorb)))
            ootplus = ootplus[selord]
            ootpv = ootpv[selord]
            ootminus = np.array(ootminus)
            ootmv = np.array(ootmv)
            selord = np.argsort(abs(ootminus - np.mean(inorb)))
            ootminus = ootminus[selord]
            ootmv = ootmv[selord]
            trash = []
            pureoot = []
            keep = None
            for thisorb in ootplus:
                ckeep = keep is not None
                badcond = np.sum(orbits[selv] == thisorb) < 7
                # print(thisorb,'ootplus badcond',badcond)
                if ckeep or badcond:
                    trash.append(int(thisorb))
                else:
                    keep = thisorb
                    pureoot.append(thisorb)
                    pass
                pass
            keep = None
            for thisorb in ootminus:
                ckeep = keep is not None
                zorb = zoot[selv][orbits[selv] == thisorb]
                badcond = np.sum(zorb < -(1e0 + rpors)) < 7
                # print(thisorb,'ootminus badcond',badcond)
                if thisorb not in inorb:
                    if ckeep or badcond or (thisorb in [firstorb]):
                        trash.append(int(thisorb))
                        pass
                    elif (thisorb not in inorb) and (thisorb not in [firstorb]):
                        keep = thisorb
                        pureoot.append(thisorb)
                        pass
                    pass
                pass
            # COMPENSATE UNBALANCED OOT DATA ---------------------------------------------
            innout = [int(o) for o in set(orbits[selv]) if o not in trash]
            pickmeup = [int(o) for o in trash if o in ootminus]
            if (np.sum(zoot[selv] > (1e0 + rpors)) < 3) and pickmeup:
                dist = list(abs(np.array(pickmeup) - np.mean(innout)))
                if pickmeup[dist.index(min(dist))] not in [firstorb]:
                    trash.pop(trash.index(pickmeup[dist.index(min(dist))]))
                    log.warning(
                        '--< Missing OOT+ data, adding orbit: %s',
                        str(int(pickmeup[dist.index(min(dist))])),
                    )
                    pass
                pass
            pickmeup = [int(o) for o in trash if o in ootplus]
            if (np.sum(zoot[selv] < -(1e0 + rpors)) < 3) and pickmeup:
                dist = list(abs(np.array(pickmeup) - np.mean(innout)))
                if pickmeup[dist.index(min(dist))] not in [firstorb]:
                    trash.pop(trash.index(pickmeup[dist.index(min(dist))]))
                    log.warning(
                        '--< Missing OOT- data, adding orbit: %s',
                        str(int(pickmeup[dist.index(min(dist))])),
                    )
                    pass
                pass
            log.info('>-- Visit %s', str(int(v)))
            log.info('>-- Orbit %s', str([int(o) for o in set(orbits[selv])]))
            log.info('>-- Trash %s', str(trash))
            # UPDATE IGNORE FLAG WITH REJECTED ORBITS ------------------------------------
            if trash and (selftype in ['transit', 'eclipse']):
                for o in trash:
                    select = orbits[selv] == o
                    vignore = ignore[selv]
                    vignore[select] = True
                    ignore[selv] = vignore
                    pass
                pass
            # VISIT SELECTION ------------------------------------------------------------
            selv = selv & (~ignore)
            viss = list(np.array(spectra)[selv])
            visw = list(np.array(wave)[selv])
            cwave, _t = tplbuild(
                viss, visw, vrange, disp[selv] * 1e-4, medest=True
            )
            # OUT OF TRANSIT ORBITS SELECTION --------------------------------------------
            # print('pureoot:',pureoot)
            # print(' selv sumcheck',np.sum(selv),'out of',len(selv))
            selvoot = selv & np.array([(test in pureoot) for test in orbits])
            selvoot = selvoot & (abs(zoot) > (1e0 + rpors))
            voots = list(np.array(spectra)[selvoot])
            vootw = list(np.array(wave)[selvoot])
            ivoots = []
            for s, w in zip(voots, vootw):
                itps = np.interp(
                    np.array(cwave), w, s, left=np.nan, right=np.nan
                )
                ivoots.append(itps)
                pass
            pureootext = pureoot.copy()
            if firstorb in orbits[selv]:
                fovoots = list(np.array(spectra)[selv])
                fovootw = list(np.array(wave)[selv])
                pureootext.append(firstorb)
                foivoots = []
                for s, w in zip(fovoots, fovootw):
                    itps = np.interp(
                        np.array(cwave), w, s, left=np.nan, right=np.nan
                    )
                    foivoots.append(itps)
                    pass
                pass
            if True in selvoot:
                # BREATHING CORRECTION ---------------------------------------------------
                hstbreath = {}
                for thisorb in pureootext:
                    alltfo = []
                    alldfo = []
                    allito = []
                    allslo = []
                    if thisorb in [firstorb]:
                        selorb = orbits[selv] == thisorb
                        fotime = time[selv][selorb]
                        zorb = zoot[selv][selorb]
                        specin = [s for s, ok in zip(foivoots, selorb) if ok]
                        wavein = [cwave] * len(specin)
                        _t, fos = tplbuild(
                            specin,
                            wavein,
                            vrange,
                            (disp[selv][selorb]) * 1e-4,
                            superres=True,
                        )
                        pass
                    else:
                        selorb = orbits[selvoot] == thisorb
                        fotime = time[selvoot][selorb]
                        zorb = zoot[selvoot][selorb]
                        specin = [s for s, ok in zip(ivoots, selorb) if ok]
                        wavein = [cwave] * len(specin)
                        _t, fos = tplbuild(
                            specin,
                            wavein,
                            vrange,
                            (disp[selvoot][selorb]) * 1e-4,
                            superres=True,
                        )
                        pass
                    for eachfos in fos:
                        mintscale = np.min(abs(np.diff(np.sort(fotime))))
                        maxtscale = np.max(fotime) - np.min(fotime)
                        minoscale = np.log10(mintscale * 36e2 * 24)
                        maxoscale = np.log10(maxtscale * 36e2 * 24)
                        maxdelay = np.log10(5e0 * maxtscale * 36e2 * 24)
                        maxrfos = np.nanmax(fos) / np.nanmedian(fos)
                        minrfos = np.nanmin(fos) / np.nanmedian(fos)
                        params = lm.Parameters()
                        params.add('oitcp', value=1e0, min=minrfos, max=maxrfos)
                        params.add(
                            'oslope',
                            value=1e-4,
                            min=(minrfos - maxrfos) / maxtscale,
                            max=(maxrfos - minrfos) / maxtscale,
                        )
                        if 'HST' in ext:  # empirically fit start point model
                            coef = 0.3494939103124791
                            ologtau_start = maxoscale * coef + minoscale * (
                                1 - coef
                            )
                        else:
                            ologtau_start = np.mean([minoscale, maxoscale])
                        params.add(
                            'ologtau',
                            value=ologtau_start,
                            min=minoscale,
                            max=maxoscale,
                        )
                        if 'HST' in ext:  # empirically fit start point model
                            coef = 0.7272498969170312
                            ologdelay_start = maxdelay * coef + minoscale * (
                                1 - coef
                            )
                        else:
                            ologdelay_start = np.mean([minoscale, maxdelay])
                        params.add(
                            'ologdelay',
                            value=ologdelay_start,
                            min=minoscale,
                            max=maxdelay,
                        )
                        normcond = zorb > np.nanmedian(zorb)
                        if True in normcond:
                            normfordata = np.nanmedian(
                                np.array(eachfos)[normcond]
                            )
                            ndata = np.array(eachfos) / normfordata
                            pass
                        else:
                            ndata = np.array(eachfos) / np.nanmedian(eachfos)
                        if np.sum(np.isfinite(ndata)) > 4:
                            lmout = lm.minimize(
                                hstramp,
                                params,
                                args=(fotime, ndata),
                                method='cg',
                            )
                            alltfo.append(lmout.params['ologtau'].value)
                            alldfo.append(lmout.params['ologdelay'].value)
                            allito.append(lmout.params['oitcp'].value)
                            allslo.append(lmout.params['oslope'].value)
                            pass
                        pass
                    params = lm.Parameters()
                    params.add('oitcp', value=np.nanmedian(allito))
                    params.add('oslope', value=np.nanmedian(allslo))
                    params.add('ologtau', value=np.nanmedian(alltfo))
                    params.add('ologdelay', value=np.nanmedian(alldfo))
                    hstbreath[str(int(thisorb))] = params
                    if False in np.isfinite(
                        [np.nanmedian(alltfo), np.nanmedian(alldfo)]
                    ):
                        log.warning(
                            '--< No ramp for Visit :%s Orbit: %s',
                            str(int(v)),
                            str(int(thisorb)),
                        )
                        pass
                    pass
                viss = np.array(viss)
                visw = np.array(visw)
                for spec in viss.T:
                    for orb in set(orbits[selv]):
                        selorb = orbits[selv] == orb
                        if (orb in pureoot) or (orb in [firstorb]):
                            model = hstramp(
                                hstbreath[str(int(orb))], time[selv][selorb]
                            )
                            pass
                        elif hstbreath:
                            choice = [int(key) for key in hstbreath]
                            if (firstorb in choice) and (len(choice) > 1):
                                choice.pop(choice.index(firstorb))
                                pass
                            diff = list(abs(np.array(choice) - orb))
                            closest = diff.index(min(diff))
                            model = hstramp(
                                hstbreath[str(choice[closest])],
                                time[selv][selorb],
                            )
                            pass
                        else:
                            model = np.array([1e0] * np.sum(selorb))
                        if np.all(np.isfinite(model)):
                            spec[selorb] /= model
                        pass
                    pass
                # PHOTON NOISE ESTIMATE --------------------------------------------------
                photnoise = np.sqrt(abs(viss.copy()))
                for phnoise in photnoise.T:
                    phnoise /= np.sqrt(scanlen[selv])
                # DOUBLE SCAN CORRECTION -------------------------------------------------
                vlincorr = visits[selv]
                if len(set(dvisits[selv])) > 1:
                    vlincorr = dvisits[selv]
                ordsetds = np.sort(list(set(vlincorr))).astype(int)
                ootinv = abs(zoot[selv]) > (1e0 + rpors)
                for dsscan in ordsetds:
                    # WAVELENGTH INTERPOLATION -------------------------------------------
                    thisscan = (vlincorr == dsscan) & ootinv
                    fos = []
                    wfos = []
                    allvissts = viss[thisscan].flatten()
                    allviswts = visw[thisscan].flatten()
                    # new allviswtc calculation, from Raissa 10/10/23
                    yfc = []
                    for gcv in visw[thisscan]:
                        yfc.extend(gcv)
                    allviswts = np.array(yfc)
                    dcwave = [np.diff(cwave)[0]]
                    dcwave.extend(np.diff(cwave))
                    for cw, dcw in zip(cwave, dcwave):
                        select = allviswts > (cw - dcw / 2e0)
                        select = select & (allviswts < (cw + dcw / 2e0))
                        fos.append(allvissts[select])
                        wfos.append(allviswts[select])
                        pass
                    witp = {}
                    for eachwfos, eachfos, cw in zip(wfos, fos, cwave):
                        eachwfos = np.array(eachwfos)
                        eachfos = np.array(eachfos)
                        finval = np.isfinite(eachfos)
                        key = cwave.index(cw)
                        if 'G430' in ext:
                            polyorder = 1
                        else:
                            polyorder = 3
                        if np.sum(finval) > (polyorder + 1):
                            poly = np.poly1d(
                                np.polyfit(
                                    eachwfos[finval], eachfos[finval], polyorder
                                )
                            )
                            witp[str(key)] = poly
                        pass
                    thisscan = vlincorr == dsscan
                    vtsdt = []
                    ptsdt = []
                    for spec, wspec, phnoise in zip(
                        viss[thisscan], visw[thisscan], photnoise[thisscan]
                    ):
                        wavecorr = []
                        for w in wspec:
                            if (w < np.min(vrange)) or (w > np.max(vrange)):
                                wavecorr.append(np.nan)
                                pass
                            else:
                                diff = list(abs(np.array(cwave) - w))
                                closest = diff.index(min(diff))
                                if str(closest) in witp:
                                    wavecorr.append(witp[str(closest)](w))
                                    pass
                                else:
                                    wavecorr.append(np.nan)
                                pass
                            pass
                        wavecorr = np.array(wavecorr)
                        vtsdt.append(spec / wavecorr)
                        ptsdt.append(phnoise / wavecorr)
                        pass
                    viss[thisscan] = np.array(vtsdt)
                    photnoise[thisscan] = np.array(ptsdt)
                    pass
                # DATA CONSISTENCY AND QUALITY CHECK -------------------------------------
                wanted = []
                for w, s, pn, zv in zip(visw, viss, photnoise, zoot[selv]):
                    wselect = (w >= np.min(vrange)) & (w <= np.max(vrange))
                    if (True in wselect) and (abs(zv) > (1e0 + rpors)):
                        wanted.append(np.nanstd(s[wselect]) / np.nanmedian(pn))
                        pass
                    pass
                nscale = np.round(np.percentile(wanted, 50))
                log.info(
                    '--< Visit %s: Noise scale %s', str(int(v)), str(nscale)
                )
                # FLAGGING THRESHOLD
                noisescalethr = 5e0
                if nscale <= noisescalethr:
                    nscale = noisescalethr
                    pass
                elif (nscale > noisescalethr) and (not singlevisit):
                    log.warning(
                        '--< Visit %s: Noise scale %s above %s',
                        str(int(v)),
                        str(int(nscale)),
                        str(int(noisescalethr)),
                    )
                    nscale = 2e0
                    pass
                check = []
                for w, s, pn in zip(visw, viss, photnoise):
                    wselect = (w >= np.min(vrange)) & (w <= np.max(vrange))
                    if True in wselect:
                        crit = np.nanstd(s[wselect]) < (
                            nscale * np.nanmedian(pn)
                        )
                        check.append(crit)
                        pass
                    else:
                        check.append(False)
                    pass
                check = np.array(check)
                rejrate = check.size - np.sum(check)
                log.info(
                    '--< Visit %s: Rejected %s/%s',
                    str(int(v)),
                    str(rejrate),
                    str(check.size),
                )
                dataoot = viss[(abs(z[selv]) > (1e0 + rpors)) & check]
                waveoot = visw[(abs(z[selv]) > (1e0 + rpors)) & check]
                stdoot = []
                for s, w in zip(dataoot, waveoot):
                    wselect = (w >= np.min(vrange)) & (w <= np.max(vrange))
                    if True in wselect:
                        stdoot.append(np.nanstd(s[wselect]))
                    pass
                thrz = np.nanmedian(stdoot) + 3e0 * np.nanstd(stdoot)
                checkz = []
                for w, s, zv in zip(visw, viss, zoot[selv]):
                    wselect = (w >= np.min(vrange)) & (w <= np.max(vrange))
                    if True in wselect:
                        if abs(zv) > (1e0 + rpors):
                            critz = abs(1e0 - np.nanmean(s[wselect])) < thrz
                            pass
                        else:
                            critz = np.nanmean(s[wselect]) - 1e0 < thrz
                        checkz.append(critz)
                        if not critz:
                            log.warning(
                                '--< Visit %s: Excluding averaged spectrum %s',
                                str(int(v)),
                                str(np.nanmean(s[wselect])),
                            )
                            pass
                        pass
                    else:
                        checkz.append(True)
                    pass
                check = check & np.array(checkz)  # comment if G430L
                wellcondin = np.sum(abs(zoot[selv][check]) < (1e0 + rpors)) > 3
                if not ((np.sum(check) > 9) and wellcondin) and singlevisit:
                    wellcondin = True
                    check = check | True
                    log.warning(
                        '--< Visit %s: %s',
                        str(int(v)),
                        'Single visit exception',
                    )
                    pass
                if (np.sum(check) > 9) and wellcondin:
                    vnspec = np.array(viss)[check]
                    nphotn = np.array(photnoise)[check]
                    visw = np.array(visw)
                    eclphase = phase[selv][check]
                    if selftype in ['eclipse']:
                        eclphase[eclphase < 0] = eclphase[eclphase < 0] + 1e0
                        pass
                    out['data'][p]['visits'].append(int(v))
                    out['data'][p]['dvisnum'].append(set(visits[selv]))
                    out['data'][p]['nspec'].append(vnspec)
                    out['data'][p]['wavet'].append(cwave)
                    out['data'][p]['wave'].append(visw[check])
                    out['data'][p]['time'].append(time[selv][check])
                    out['data'][p]['orbits'].append(orbits[selv][check])
                    out['data'][p]['dispersion'].append(disp[selv][check])
                    out['data'][p]['z'].append(z[selv][check])
                    out['data'][p]['phase'].append(eclphase)
                    out['data'][p]['photnoise'].append(nphotn)
                    out['data'][p]['stdns'].append(
                        np.nanstd(np.nanmedian(viss, axis=1))
                    )
                    out['data'][p]['hstbreath'].append(hstbreath)

                else:
                    if wellcondin:
                        out['data'][p]['trial'].append(
                            'Spectral Variance Excess'
                        )
                        pass
                    else:
                        out['data'][p]['trial'].append('Missing IT Data')
                    out['data'][p]['vignore'].append(v)
                    if (
                        len(tme[selftype]) - len(out['data'][p]['vignore'])
                    ) < 2:
                        singlevisit = True
                        pass
                    pass
                pass
            else:
                out['data'][p]['trial'].append('Not Enough OOT Data')
                out['data'][p]['vignore'].append(v)
                if (len(tme[selftype]) - len(out['data'][p]['vignore'])) < 2:
                    singlevisit = True
                    pass
                pass
            pass

        # VARIANCE EXCESS FROM LOST GUIDANCE ---------------------------------------------
        kickout = []
        if len(out['data'][p]['stdns']) > 2:
            stdns = np.array(out['data'][p]['stdns'])
            vthr = np.nanpercentile(stdns, 66, interpolation='nearest')
            ref = np.nanmean(stdns[stdns <= vthr])
            vesel = abs((stdns / ref - 1e0) * 1e2) > 5e1
            kickout = list(np.array(out['data'][p]['visits'])[vesel])
            pass
        # TEST FOR SEPARATE VISITS -------------------------------------------------------
        # GJ 1132
        # kickout = [1, 2, 3, 4]
        if kickout:
            for v in kickout:
                i2pop = out['data'][p]['visits'].index(v)
                out['data'][p]['visits'].pop(i2pop)
                out['data'][p]['dvisnum'].pop(i2pop)
                out['data'][p]['wavet'].pop(i2pop)
                out['data'][p]['nspec'].pop(i2pop)
                out['data'][p]['wave'].pop(i2pop)
                out['data'][p]['time'].pop(i2pop)
                out['data'][p]['orbits'].pop(i2pop)
                out['data'][p]['dispersion'].pop(i2pop)
                out['data'][p]['z'].pop(i2pop)
                out['data'][p]['phase'].pop(i2pop)
                out['data'][p]['photnoise'].pop(i2pop)
                out['data'][p]['trial'].append('Lost Guidance Variance Excess')
                out['data'][p]['vignore'].append(v)
                pass
            pass
        for v, m in zip(out['data'][p]['vignore'], out['data'][p]['trial']):
            log.info('--< Visit %s: %s', str(int(v)), str(m))
            pass

        # SAVE A PLOT FOR EACH VISIT ----------------------------------------------------
        #  - flux as a function of wavelength on the left
        #  - flux as a function of orbital phase on the right (whitelight)

        # set the point color based on the orbit number
        orbitColors = mpl.cm.viridis

        vrange = out['data'][p]['vrange']
        out['data'][p]['plot_normalized_byvisit'] = []
        for index, v in enumerate(out['data'][p]['visits']):
            # lastorbit = np.max(out['data'][p]['orbits'][index])
            phasemin = np.min(out['data'][p]['phase'][index])
            phasemax = np.max(out['data'][p]['phase'][index])

            myfig = plt.figure(figsize=(20, 5))
            myfig.subplots_adjust(
                wspace=0.25
            )  # add some space between the two panels
            myfig.subplots_adjust(left=0.05)
            myfig.subplots_adjust(right=0.99)
            plt.subplot(1, 3, 1)
            plt.title('Visit: ' + str(v))
            for waves, normed_flux, phase, orbit in zip(
                out['data'][p]['wave'][index],
                out['data'][p]['nspec'][index],
                out['data'][p]['phase'][index],
                out['data'][p]['orbits'][index],
            ):
                select = (waves > np.min(vrange)) & (waves < np.max(vrange))
                # option to set color as function of orbit
                # clr = orbitColors((orbit - 1) / (lastorbit - 1))
                # option to set color as function of phase/time
                clr = orbitColors((phase - phasemin) / (phasemax - phasemin))
                plt.plot(waves[select], normed_flux[select], 'o', c=clr)
            plt.ylabel('Normalized Flux')
            plt.xlabel('Wavelength [$\\mu$m]')
            plt.xlim(np.min(vrange), np.max(vrange))
            yrange = plt.ylim()

            plt.subplot(1, 3, 2)
            plt.title('Visit: ' + str(v))
            for waves, normed_flux, phase, orbit in zip(
                out['data'][p]['wave'][index],
                out['data'][p]['nspec'][index],
                out['data'][p]['phase'][index],
                out['data'][p]['orbits'][index],
            ):
                select = (waves > np.min(vrange)) & (waves < np.max(vrange))
                whitelightpoint = np.median(normed_flux[select])
                # option to set color as function of orbit
                # clr = orbitColors((orbit - 1) / (lastorbit - 1))
                # option to set color as function of phase/time
                clr = orbitColors((phase - phasemin) / (phasemax - phasemin))
                plt.plot(
                    phase,
                    whitelightpoint,
                    'o',
                    c=clr,
                    label='orbit: ' + str(int(orbit)),
                )

                # alternate: show all the wavelength points, not just the whitelight median
                plt.plot(
                    [phase] * len(normed_flux[select]),
                    normed_flux[select],
                    'o',
                    c=clr,
                    label='orbit: ' + str(int(orbit)),
                )

            # vertical dashed lines showing the in-transit times
            # print(' Dashed lines for in-transit phases:',
            #      intransit_phase_min,intransit_phase_max)
            plt.plot([intransit_phase_min, intransit_phase_min], [0, 10], 'k--')
            plt.plot([intransit_phase_max, intransit_phase_max], [0, 10], 'k--')
            plt.ylim(yrange)
            # plt.legend()
            plt.ylabel('Normalized Flux')
            plt.xlabel('Orbital Phase')

            plt.subplot(1, 3, 3)
            plt.title('Visit: ' + str(v))
            for waves, normed_flux, phase, orbit in zip(
                out['data'][p]['wave'][index],
                out['data'][p]['nspec'][index],
                out['data'][p]['phase'][index],
                out['data'][p]['orbits'][index],
            ):
                select = (waves > np.min(vrange)) & (waves < np.max(vrange))
                whitelightpoint = np.median(normed_flux[select])
                # option to set color as function of orbit
                # clr = orbitColors((orbit - 1) / (lastorbit - 1))
                # option to set color as function of phase/time
                clr = orbitColors((phase - phasemin) / (phasemax - phasemin))
                plt.plot(
                    phase,
                    whitelightpoint,
                    'o',
                    c=clr,
                    label='orbit: ' + str(int(orbit)),
                )

                # alternate: show all the wavelength points, not just the whitelight median
                # plt.plot([phase]*len(normed_flux[select]),
                #         normed_flux[select], 'o', c=clr, label='orbit: '+str(int(orbit)))

            # vertical dashed lines showing the in-transit times
            # print(' Dashed lines for in-transit phases:',
            #      intransit_phase_min,intransit_phase_max)
            plt.plot([intransit_phase_min, intransit_phase_min], [0, 10], 'k--')
            plt.plot([intransit_phase_max, intransit_phase_max], [0, 10], 'k--')
            plt.ylim(yrange)
            # plt.legend()
            plt.ylabel('Normalized Flux')
            plt.xlabel('Orbital Phase')

            # (need to import excalibur and os for this)
            # saveDir = os.path.join(excalibur.context['data_dir'], 'bryden/')
            # plt.savefig(saveDir + 'norm_'+ext+' visit'+str(v)+'.png')

            out['data'][p]['plot_normalized_byvisit'].append(
                save_plot_tosv(myfig)
            )
            if verbose:
                plt.show()
            plt.close(myfig)

        if out['data'][p]['visits']:
            normed = True
            out['STATUS'].append(True)
            pass
        pass
    return normed


# ------------------- ------------------------------------------------
# -- TEMPLATE BUILDER -- ---------------------------------------------
def scube(allspec, allwaves, name='', verbose=False):
    '''
    GMR: Stellar Super-resolution Spectrum from out of transit spectra
    [I] allspec: out of transit spectra
    [I] allwaves: associated wavelengths
    [O] twve: template wavelength grid
    [O] tspc: template normalization spectrum
    '''
    slc = np.isfinite(allwaves[0])
    zwve = allwaves[0][slc]
    twve = []
    tspc = []
    mask = ~np.isfinite(allwaves)
    allwaves[mask] = -1
    allspec[mask] = -1
    argsdict = {
        'progbar': verbose,
        'progsizemax': 35,
        'lbllen': 20,
        'proginprompt': True,
    }
    progbar = nerdclub.Progressbar(argsdict, '>-- SCUBE ' + name, zwve)
    for iw, w in enumerate(zwve):
        if (iw - 1) < 0:
            left = 0
        else:
            left = (w - zwve[iw - 1]) / 2.0
        if (iw + 1) > (zwve.size - 1):
            right = 0
        else:
            right = (zwve[iw + 1] - w) / 2.0
        radius = np.nanmax([left, right])
        select = np.abs(allwaves - w) <= radius
        twve.append(np.nanmedian(allwaves[select]))
        tspc.append(np.nanmedian(allspec[select]))
        progbar.update()
        pass
    progbar.close()
    return twve, tspc


def tplbuild(
    spectra, wave, vrange, disp, superres=False, medest=False, verbose=False
):
    '''
    G. ROUDIER: Builds a spectrum template according to the peak in population density
    per wavelength bins
    '''
    allspec = []
    for s in spectra.copy():
        allspec.extend(s)
    allwave = []
    for w in wave.copy():
        allwave.extend(w)
    allspec = np.array(allspec)
    allwave = np.array(allwave)
    vdisp = np.nanmean(disp)
    wavet = []
    template = []
    guess = [np.min(vrange) - vdisp / 2e0]
    while guess[-1] < (max(vrange) + vdisp / 2e0):
        dist = abs(allwave - guess[-1])
        selwave = list(allwave[dist < vdisp])
        selspec = list(allspec[dist < vdisp])
        seldist = list(dist[dist < vdisp])
        if seldist:
            if np.min(seldist) < (vdisp / 2e0):
                cluster = [selwave[seldist.index(min(seldist))]]
                cloud = [selspec[seldist.index(min(seldist))]]
                selwave.pop(seldist.index(min(seldist)))
                selspec.pop(seldist.index(min(seldist)))
                while (len(cluster) < disp.size) and selwave:
                    seldist = abs(np.array(selwave) - np.median(cluster))
                    if np.min(seldist) < (vdisp / 2e0):
                        seldist = list(seldist)
                        cluster.append(selwave[seldist.index(min(seldist))])
                        cloud.append(selspec[seldist.index(min(seldist))])
                        selwave.pop(seldist.index(min(seldist)))
                        selspec.pop(seldist.index(min(seldist)))
                        pass
                    else:
                        seldist = list(seldist)
                        selwave.pop(seldist.index(min(seldist)))
                        selspec.pop(seldist.index(min(seldist)))
                        pass
                    pass
                if superres:
                    wavet.append(cluster)
                    template.append(cloud)
                    pass
                elif True in np.isfinite(cloud):
                    if medest:
                        arrcluster = np.array(cluster)
                        arrcloud = np.array(cloud)
                        wavet.append(
                            np.median(arrcluster[np.isfinite(arrcloud)])
                        )
                        template.append(
                            np.median(arrcloud[np.isfinite(arrcloud)])
                        )
                        pass
                    else:
                        arrcluster = np.array(cluster)
                        arrcloud = np.array(cloud)
                        wavet.append(np.mean(arrcluster[np.isfinite(arrcloud)]))
                        template.append(
                            np.mean(arrcloud[np.isfinite(arrcloud)])
                        )
                        pass
                    pass
                finiteloop = np.median(cluster) + vdisp
                pass
            finiteloop = guess[-1] + vdisp
            pass
        else:
            finiteloop = guess[-1] + vdisp
        while finiteloop in guess:
            finiteloop += vdisp
        guess.append(finiteloop)
        if verbose:
            log.info(
                '>-- %s/%s', str(guess[-1]), str(max(vrange) + vdisp / 2e0)
            )
        pass
    return wavet, template


# ---------------------- ---------------------------------------------
# -- WHITE LIGHT CURVE -- --------------------------------------------
def wlversion():
    '''
    G. ROUDIER: 1.2.0 includes a multi instrument orbital solution
    K. PEARSON: 1.2.2 new eclipse model + priors from transit
              : 1.2.3 new priors
    N. HUBERFE: 1.2.4 new priors
    K. PEARSON: 1.2.5 nested sampling for spitzer
    K. PEARSON: 1.2.6 jwst support
    K. PEARSON: 1.2.7 C-optimized for spitzer
    S. KANTAMNENI: 1.3.0 Created key for simulated whitelight data
    G. ROUDIER: 1.3.1 pytensor compatibility
    '''
    return dawgie.VERSION(1, 3, 1)


def hstwhitelight(
    allnrm,
    fin,
    out,
    allext,
    selftype,
    runtime_params,
    chainlen=int(1e4),
    verbose=False,
    debug=False,
):
    '''
    G. ROUDIER: Combined orbital parameters recovery
    '''
    priors = fin['priors'].copy()
    candidates = list(map(chr, range(97, 123)))
    planetloop = []
    for nrm in allnrm:
        planetloop.extend(
            [
                p
                for p in nrm['data'].keys()
                if (p in candidates) and (p not in planetloop)
            ]
        )
        pass
    for p in planetloop:
        rpors = priors[p]['rp'] / priors['R*'] * ssc['Rjup/Rsun']
        maxvis = 0
        visits = []
        orbits = []
        time = []
        wave = []
        nspec = []
        sep = []
        phase = []
        photnoise = []
        allfltrs = []
        allvisits = []
        pnrmlist = [nrm for nrm in allnrm if p in nrm['data']]
        pextlist = [
            thisext for nrm, thisext in zip(allnrm, allext) if p in nrm['data']
        ]
        ext = ''
        for thisext in pextlist:
            if ext:
                ext = ext + '+' + thisext
                pass
            else:
                ext = thisext
                pass
            pass
        # Combines into a single dataset
        for nrm, fltr in zip(pnrmlist, pextlist):
            # Combined visit numbering
            visits.extend([nv + maxvis for nv in nrm['data'][p]['visits']])
            maxvis = maxvis + np.max(visits)
            orbits.extend((nrm['data'][p]['orbits']))
            time.extend((nrm['data'][p]['time']))
            wave.extend((nrm['data'][p]['wave']))
            nspec.extend((nrm['data'][p]['nspec']))
            sep.extend((nrm['data'][p]['z']))
            phase.extend((nrm['data'][p]['phase']))
            photnoise.extend((nrm['data'][p]['photnoise']))
            allfltrs.extend([fltr] * len(nrm['data'][p]['visits']))
            # Original visit numbering
            allvisits.extend(nrm['data'][p]['visits'])
            pass
        out['data'][p] = {}
        out['data'][p]['nspec'] = nspec
        out['data'][p]['wave'] = wave
        out['data'][p]['visits'] = visits
        out['data'][p]['orbits'] = orbits
        allwhite = []
        allerrwhite = []
        flatminww = []
        flatmaxww = []

        for index, _v in enumerate(visits):
            white = []
            errwhite = []
            for w, s, e in zip(wave[index], nspec[index], photnoise[index]):
                select = np.isfinite(s)
                if True in select:
                    white.append(np.nanmean(s[select]))
                    errwhite.append(
                        np.nanmedian(e[select]) / np.sqrt(np.nansum(select))
                    )
                    pass
                else:
                    white.append(np.nan)
                    errwhite.append(np.nan)
                    pass
                flatminww.append(min(w[select]))
                flatmaxww.append(max(w[select]))
                pass
            allwhite.append(white)
            allerrwhite.append(errwhite)
            pass
        flaterrwhite = []
        for r in allerrwhite:
            flaterrwhite.extend(r)
            pass
        flaterrwhite = np.array(flaterrwhite)
        flatwhite = []
        for w in allwhite:
            flatwhite.extend(w)
            pass
        flatwhite = np.array(flatwhite)
        flatz = []
        for z in sep:
            flatz.extend(z)
            pass
        flatz = np.array(flatz)
        flatphase = []
        for ph in phase:
            flatphase.extend(ph)
            pass
        flatphase = np.array(flatphase)
        allwwmin = min(flatminww)
        allwwmax = max(flatmaxww)
        renorm = np.nanmean(flatwhite[abs(flatz) > 1e0 + rpors])
        flatwhite /= renorm
        flaterrwhite /= renorm
        allwhite = [np.array(aw) / renorm for aw in allwhite]
        allerrwhite = [np.array(aew) / renorm for aew in allerrwhite]
        out['data'][p]['allwhite'] = allwhite
        out['data'][p]['phase'] = phase
        out['data'][p]['flatphase'] = flatphase
        # LIMB DARKENING ---------------------------------------------
        if selftype in ['transit']:  # TRANSIT
            whiteld = createldgrid(
                [allwwmin],
                [allwwmax],
                priors,
                segmentation=int(10),
            )
            g1, g2, g3, g4 = whiteld['LD']
            pass
        else:  # ECLIPSE
            g1, g2, g3, g4 = [[0], [0], [0], [0]]
            pass
        out['data'][p]['whiteld'] = [g1[0], g2[0], g3[0], g4[0]]
        # If visit does not probe ingress or egress
        # we do not let tknot be a free parameter
        ttv = []
        allttvs = []
        allttvfltrs = []
        for index, v in enumerate(visits):
            select = (abs(sep[index]) < (1e0 + rpors)) & (
                abs(sep[index]) > (1e0 - rpors)
            )
            if True in select:
                ttv.append(v)
                # I dont remember the use of the original numbering here
                allttvs.append(allvisits[index])
                allttvfltrs.append(allfltrs[index])
                pass
            pass
        # PRIORS -----------------------------------------------------
        tmjd = priors[p]['t0']
        if tmjd > 2400000.5:
            tmjd -= 2400000.5
            pass
        period = priors[p]['period']
        ecc = priors[p]['ecc']
        inc = priors[p]['inc']
        smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
        ootstd = np.nanstd(flatwhite[abs(flatz) > 1e0 + rpors])
        taurprs = 1e0 / (rpors * 1e-2) ** 2
        ttrdur = np.arcsin((1e0 + rpors) / smaors)
        trdura = priors[p]['period'] * ttrdur / np.pi
        mintscale = []
        maxtscale = []
        for i, tvs in enumerate(time):
            mintscale.append(np.nanmin(abs(np.diff(np.sort(tvs)))))
            for o in set(orbits[i]):
                maxtscale.append(
                    np.nanmax(tvs[orbits[i] == o])
                    - np.nanmin(tvs[orbits[i] == o])
                )
                pass
            pass
        tautknot = 1e0 / (3e0 * np.nanmin(mintscale)) ** 2
        tknotmin = tmjd - np.nanmax(maxtscale) / 2e0
        tknotmax = tmjd + np.nanmax(maxtscale) / 2e0
        lowinc = 0e0
        upinc = 9e1
        if priors[p]['inc'] != 9e1:
            if priors[p]['inc'] > 9e1:
                lowinc = 9e1
                upinc = 9e1 + 18e1 * np.arcsin(1e0 / smaors) / np.pi
                pass
            if priors[p]['inc'] < 9e1:
                lowinc = 9e1 - 18e1 * np.arcsin(1e0 / smaors) / np.pi
                upinc = 9e1
                pass
            pass
        tauinc = 1e0 / (priors[p]['inc'] * 1e-2) ** 2
        # INSTRUMENT MODEL PRIORS --------------------------------------------------------
        tauvs = 1e0 / ((1e-2 / trdura) ** 2)
        tauvi = 1e0 / (ootstd**2)
        selectfit = np.isfinite(flatwhite)
        tauwhite = 1e0 / ((np.nanmedian(flaterrwhite)) ** 2)
        if tauwhite == 0:
            tauwhite = 1e0 / (ootstd**2)
            pass
        shapettv = max(2, len(ttv))
        shapevis = max(2, len(visits))
        fixedpars = {}
        if priors[p]['inc'] != 9e1:
            fixedinc = False
            pass
        else:
            fixedpars['inc'] = 9e1
            fixedinc = True
            pass
        if 'eclipse' in selftype:
            fixedpars['inc'] = priors[p]['inc']
            fixedinc = True
            pass
        # GMR: Should handle that better in the future for STIS
        if 'WFC3' not in ext:
            fixedpars['inc'] = priors[p]['inc']
            fixedinc = True
            pass

        nodes = []
        nodeshape = []
        prior_ranges = {}
        prior_center = {}
        with pymc.Model():
            # --< PRIORS >--
            # RP/RS
            rprs = pymc.TruncatedNormal(
                'rprs',
                mu=rpors,
                tau=taurprs,
                lower=rpors / 2e0,
                upper=2e0 * rpors,
            )
            prior_ranges['rprs'] = [rpors / 2e0, 2e0 * rpors]
            prior_center['rprs'] = rpors
            nodes.append(rprs)
            nodeshape.append(1)
            # TKNOTS
            if 'WFC3' in ext:
                alltknot = pymc.TruncatedNormal(
                    'dtk',
                    mu=tmjd,
                    tau=tautknot,
                    lower=tknotmin,
                    upper=tknotmax,
                    shape=shapettv,
                )
                for i in range(shapettv):
                    prior_ranges['dtk__' + str(i)] = [
                        tknotmin,
                        tknotmax,
                    ]
                    prior_center['dtk__' + str(i)] = tmjd
                    pass
                nodes.extend(alltknot)
                nodeshape.append(shapettv)

                if 'inc' not in fixedpars:
                    inc = pymc.TruncatedNormal(
                        'inc',
                        mu=priors[p]['inc'],
                        tau=tauinc,
                        lower=lowinc,
                        upper=upinc,
                    )
                    nodes.append(inc)
                    nodeshape.append(1)
                    prior_ranges['inc'] = [lowinc, upinc]
                    prior_center['inc'] = priors[p]['inc']
                    pass
                pass
            # SYSTEMATICS
            allvslope = pymc.TruncatedNormal(
                'vslope',
                mu=0e0,
                tau=tauvs,
                lower=-3e-2 / trdura,
                upper=3e-2 / trdura,
                shape=shapevis,
            )
            for i in range(shapevis):
                # GMR: Not changing this but the prior ranges are a bit off here
                # GMR: That is axctually 3e-2
                prior_ranges['vslope__' + str(i)] = [
                    -0.02 / trdura,
                    0.02 / trdura,
                ]
                prior_center['vslope__' + str(i)] = 0e0
                pass
            nodes.extend(allvslope)
            nodeshape.append(shapevis)

            alloslope = pymc.Normal('oslope', mu=0e0, tau=tauvs, shape=shapevis)
            for i in range(shapevis):
                # GMR: Normal distribution with sigma = sqrt(tauvs**-1)
                prior_ranges['oslope__' + str(i)] = [
                    -0.02 / trdura,
                    0.02 / trdura,
                ]
                prior_center['oslope__' + str(i)] = 0e0
                pass
            nodes.extend(alloslope)
            nodeshape.append(shapevis)

            alloitcp = pymc.Normal('oitcp', mu=1e0, tau=tauvi, shape=shapevis)
            for i in range(shapevis):
                # GMR: Normal distribution with sigma = sqrt(tauvi**-1)
                prior_ranges['oitcp__' + str(i)] = [
                    1 - 2 * ootstd,
                    1 + 2 * ootstd,
                ]
                prior_center['oitcp__' + str(i)] = 1e0
                pass
            nodes.extend(alloitcp)
            nodeshape.append(shapevis)
            dctxupdt()
            dctxupdt(
                dct={
                    'observatory': 'HST',
                    'modelwrapper': 'whitelight',
                    'orbp': priors[p],
                    'ecc': ecc,
                    'g1': g1,
                    'g2': g2,
                    'g3': g3,
                    'g4': g4,
                    'orbits': orbits,
                    'period': period,
                    'selectfit': selectfit,
                    'smaors': smaors,
                    'time': time,
                    'tmjd': tmjd,
                    'ttv': ttv,
                    'visits': visits,
                    'fixedpars': fixedpars,
                    'mcmcdat': flatwhite[selectfit],
                    'mcmcsig': 1e0 / np.sqrt(tauwhite),
                    'nodeshape': nodeshape,
                },
                freeze=True,
            )
            # --< MODEL >--
            TensorModel = TensorShell()

            def LogLH(_, nodes):
                '''
                GMR: Fill in model tensor shell
                '''
                return TensorModel(nodes)

            # GMR: CustomDist will only take a list that has consistent dims,
            # hence the use of flatnodes
            _ = pymc.CustomDist(
                "likelihood",
                nodes,
                observed=flatwhite[selectfit],
                logp=LogLH,
            )
            # --------------
            # --< SAMPLING >--
            if debug:
                chainlen = int(1e2)
                pass
            else:
                chainlen = int(
                    runtime_params['transit_whitelight_chainlen'].value()
                )
                pass

            log.info('>-- HSTWHITELIGHT SAMPLER: Metropolis --<')
            sampler = pymc.Metropolis()

            log.info('>-- MCMC nodes: %s', str(prior_center.keys()))

            trace = pymc.sample(
                chainlen,
                cores=4,
                tune=int(chainlen / 2),
                compute_convergence_checks=False,
                step=sampler,
                progressbar=verbose,
            )
            mcpost = pymc.stats.summary(trace)
            # ----------------
            pass
        # --< TRACES >--
        mctrace = {}
        # GMR: Works only because the current pymc interpreter for the trace
        # uses __i as an extension for subtensors
        for key in prior_center:
            tracekeys = key.split('__')
            tracetable = trace.posterior[tracekeys[0]].values
            if len(tracekeys) > 1:
                tracetable = np.transpose(tracetable)[int(tracekeys[1])]
                mctrace[key] = np.transpose(tracetable)
                pass
            else:
                mctrace[key] = tracetable
                pass
            pass
        # --------------
        postlc = []
        postim = []
        postsep = []
        postphase = []
        postflatphase = []
        modelphase = []
        modellc = []
        ttvindex = 0
        if 'WFC3' in ext:
            if fixedinc:
                inclination = priors[p]['inc']
                pass
            else:
                inclination = np.nanmedian(mctrace['inc'])
                pass
            for i, v in enumerate(visits):
                if v in ttv:
                    posttk = np.nanmedian(mctrace[f'dtk__{ttvindex}'])
                    ttvindex += 1
                    pass
                else:
                    posttk = tmjd
                postz, postph = tm.time2z(
                    time[i],
                    inclination,
                    posttk,
                    smaors,
                    period,
                    ecc,
                )
                if selftype in ['eclipse']:
                    postph[postph < 0] = postph[postph < 0] + 1e0
                    pass
                postsep.extend(postz)
                postphase.append(postph)
                postflatphase.extend(postph)
                postlc.extend(
                    tldlc(
                        abs(postz),
                        np.nanmedian(mctrace['rprs']),
                        g1=g1[0],
                        g2=g2[0],
                        g3=g3[0],
                        g4=g4[0],
                    )
                )
                postim.append(
                    timlc(
                        time[i],
                        orbits[i],
                        vslope=np.nanmedian(mctrace[f'vslope__{i}']),
                        vitcp=1e0,
                        oslope=np.nanmedian(mctrace[f'oslope__{i}']),
                        oitcp=np.nanmedian(mctrace[f'oitcp__{i}']),
                    )
                )
                pass
            modeltimes = []
            for times in time:
                mintime = np.min(times)
                maxtime = np.max(times)
                modeltimes_thisVisit = np.linspace(
                    mintime - 0.05, maxtime + 0.05, num=1000
                )
                modeltimes.extend(list(modeltimes_thisVisit))
                pass
            postz, postph = tm.time2z(
                np.array(modeltimes),
                inclination,
                tmjd,
                smaors,
                period,
                ecc,
            )
            modelphase.extend(postph)
            modellc.extend(
                tldlc(
                    abs(postz),
                    np.nanmedian(mctrace['rprs']),
                    g1=g1[0],
                    g2=g2[0],
                    g3=g3[0],
                    g4=g4[0],
                )
            )
            pass
        else:
            omtk = ctxt.tmjd
            inclination = ctxt.orbp['inc']
            for i, v in enumerate(visits):
                postz, postph = tm.time2z(
                    time[i], inclination, omtk, smaors, period, ecc
                )
                if selftype in ['eclipse']:
                    postph[postph < 0] = postph[postph < 0] + 1e0
                    pass
                postsep.extend(postz)
                postphase.append(postph)
                postflatphase.extend(postph)
                postlc.extend(
                    tldlc(
                        abs(postz),
                        np.nanmedian(mctrace['rprs']),
                        g1=g1[0],
                        g2=g2[0],
                        g3=g3[0],
                        g4=g4[0],
                    )
                )
                postim.append(
                    timlc(
                        time[i],
                        orbits[i],
                        vslope=np.nanmedian(mctrace[f'vslope__{i}']),
                        vitcp=1e0,
                        oslope=np.nanmedian(mctrace[f'oslope__{i}']),
                        oitcp=np.nanmedian(mctrace[f'oitcp__{i}']),
                    )
                )
                pass
            pass
        out['data'][p]['postlc'] = postlc
        out['data'][p]['postim'] = postim
        out['data'][p]['postsep'] = postsep
        out['data'][p]['postphase'] = postphase
        out['data'][p]['postflatphase'] = postflatphase
        out['data'][p]['modellc'] = modellc
        out['data'][p]['modelphase'] = modelphase
        out['data'][p]['mcpost'] = mcpost
        out['data'][p]['mctrace'] = mctrace
        out['data'][p]['allttvfltrs'] = allttvfltrs
        out['data'][p]['allfltrs'] = allfltrs
        out['data'][p]['allttvs'] = allttvs
        # GMR: Something is happening with the ranges of this plot.
        # To be returned to service once everything calms down
        # out['data'][p]['plot_corner'] = plot_corner(
        #    mctrace,
        #    prior_ranges,
        #    p,
        #    savetodisk=False,
        # )
        out['data'][p]['plot_lc'] = lightcurves(
            out['data'][p], p, mergesv=True, verbose=verbose
        )
        out['data'][p]['plot_corner'] = simplecorner(mctrace, verbose=verbose)
        out['data'][p]['plot_pp'] = postpriors(
            mctrace, prior_center, nodes, verbose=verbose
        )
        out['STATUS'].append(True)
        pass
    return True


def jwstwl(
    nrm,
    fin,
    rtp,
    out,
    verbose=False,
    debug=False,
):
    '''
    GMR:JWST Whitelight
    [I]:nrm:[DICT]:transit.normalization SV as dict
    [I]:fin:[DICT]:system.finalize SV as dict
    [I]:rtp:[DICT]:runtime.autofill SV as dict
    [I/O]:out:[SV]:WhitelightSV() see states.py
          out['STATUS']:[LIST]:appending True for each planet/instrument added
          out['data'][p][det][vis]:[DICT]:output/planet/detector/visit
          out['data'][p][det][vis]['prewhite']:[LIST] Whitelight before fit
          out['data'][p][det][vis]['prewhite_err']:[LIST] prewhite errors
          out['data'][p][det][vis]['prewhite_sep']:[LIST] prewhite separation
          out['data'][p][det][vis]['valid']:[LIST] valid channels per spectrum
          out['data'][p][det][vis]['whiteld']:[LIST] white LD coefficients
          out['data'][p][det][vis]['mcpost']:[PYMC] post stats
          out['data'][p][det][vis]['mctrace']:[DICT] MCMC trace
          out['data'][p][det][vis]['lcmodel']:[ARRAY] Light curve best model
          out['data'][p][det][vis]['flatwht']:[ARRAY] White light curve
          out['data'][p][det][vis]['inmodel']:[ARRAY] Instrument Model
          out['data'][p][det][vis]['ref_IM']:[ARRAY] Instrument Model time reference
    [OPT]:imo:[INT]:Instrument Model polynomial order
    [OPT]:thr:[INT]:percentile for valid data in [100, 99, 95, 68, 50]
    [OPT]:verbose:[BOOL]:messages and plots
    [OPT]:debug:[BOOL]:highest verbosity and engineering chain length
    '''

    LETHE = None
    if rtp['transit_limbdarkening_lethe']:
        # Interpolators for LETHE
        z_grid = np.load(LETHE_dir + "/parameters/z_grid.npy")
        rprs_grid = np.load(LETHE_dir + "/parameters/rprs_grid.npy")
        grid_names = [
            '/grid_G/0.25.npy',
            '/grid_G/0.5.npy',
            '/grid_G/0.75.npy',
            '/grid_G/1.0.npy',
            '/grid_F/0.5.npy',
            '/grid_F/1.0.npy',
            '/grid_F/1.5.npy',
            '/grid_F/2.0.npy',
        ]

        LETHE = []
        for name in grid_names:
            grid = np.load(LETHE_dir + name)
            interpolator = RectBivariateSpline(z_grid, rprs_grid, grid)
            LETHE.append(interpolator)
            pass
        pass
    planetloop = [
        thisp
        for thisp in map(chr, range(97, 123))
        if thisp in nrm['data'].keys()
    ]
    prc = [100, 99, 95, 68, 50]
    priors = fin['priors'].copy()
    for pln in planetloop:
        out['data'][pln] = {}
        for det in nrm['data'][pln]['wavet']:
            out['data'][pln][det] = {}
            for vis in nrm['data'][pln]['wavet'][det]:
                out['data'][pln][det][vis] = {}
                lwv = np.nanmin(nrm['data'][pln]['wavet'][det][vis])
                mwv = np.nanmax(nrm['data'][pln]['wavet'][det][vis])
                wht = []
                whterr = []
                whttim = []
                whtsep = []
                validl = []
                stdl = []
                # GMR: FOR IM TEST ONLY SYMMETRIC LC (SPEED UP)
                maxz = np.abs(np.nanmax(nrm['data'][pln]['z'][det][vis]))
                minz = np.abs(np.nanmin(nrm['data'][pln]['z'][det][vis]))
                zlim = np.min([minz, maxz])
                for wvs, nsp, tim, sep in zip(
                    nrm['data'][pln]['wave'][det][vis],
                    nrm['data'][pln]['nspec'][det][vis],
                    nrm['data'][pln]['time'][det][vis],
                    nrm['data'][pln]['z'][det][vis],
                ):
                    select = (wvs >= lwv) & (wvs <= mwv)
                    # GMR: FOR IM TEST ONLY SYMMETRIC LC (SPEED UP)
                    if np.abs(sep) > zlim:
                        select = []
                        pass
                    if np.sum(select):
                        if verbose:
                            prclist = [
                                np.nanpercentile(np.abs(1e0 - nsp), p)
                                for p in prc
                            ]
                            slist = [
                                np.abs(1e0 - nsp) <= thisp for thisp in prclist
                            ]
                            vldlist = [select & s for s in slist]
                            pltavrl = [np.nanmean(nsp[v]) for v in vldlist]
                            pltstdl = [np.nanstd(nsp[v]) for v in vldlist]
                            errlist = [
                                ps / np.sqrt(np.sum(v))
                                for ps, v in zip(pltstdl, vldlist)
                            ]
                            validl.append(
                                vldlist[
                                    prc.index(
                                        rtp[
                                            'transit_whitelight_threshold'
                                        ].value()
                                    )
                                ]
                            )
                            stdl.append(
                                pltstdl[
                                    prc.index(
                                        rtp[
                                            'transit_whitelight_threshold'
                                        ].value()
                                    )
                                ]
                            )
                            wht.append(
                                pltavrl[
                                    prc.index(
                                        rtp[
                                            'transit_whitelight_threshold'
                                        ].value()
                                    )
                                ]
                            )
                            whterr.append(
                                errlist[
                                    prc.index(
                                        rtp[
                                            'transit_whitelight_threshold'
                                        ].value()
                                    )
                                ]
                            )
                            pass
                        else:
                            s = np.abs(1e0 - nsp) <= np.nanpercentile(
                                np.abs(1e0 - nsp),
                                rtp['transit_whitelight_threshold'].value(),
                            )
                            validl.append(select & s)
                            stdl.append(np.nanstd(nsp[select & s]))
                            wht.append(np.nanmean(nsp[select & s]))
                            # ERROR ESTIMATED ON DATA
                            whterr.append(stdl[-1] / np.sqrt(np.sum(select)))
                            pass
                        whttim.append(tim)
                        whtsep.append(sep)
                        pass
                    pass
                if debug:
                    plt.figure(figsize=(12, 9))
                    plt.title(
                        pln + ': ' + det + ' [' + vis + ']',
                        fontsize=20,
                    )
                    plt.errorbar(whttim, wht, yerr=whterr, fmt='o')
                    plt.tick_params(labelsize=18)
                    plt.show()
                    pass
                out['data'][pln][det][vis]['prewhite'] = wht
                out['data'][pln][det][vis]['prewhite_err'] = whterr
                out['data'][pln][det][vis]['prewhite_time'] = whttim
                out['data'][pln][det][vis]['prewhite_sep'] = whtsep
                out['data'][pln][det][vis]['valid'] = validl
                ldcoefs = ldtl(
                    priors['T*'],
                    priors['FEH*'],
                    priors['LOGG*'],
                    [np.nanmin(nrm['data'][pln]['wave'][det][vis])],
                    [np.nanmax(nrm['data'][pln]['wave'][det][vis])],
                )
                lclds = [c[0] for c in ldcoefs]
                out['data'][pln][det]['whiteld'] = lclds
                # PRIORS
                rpors = priors[pln]['rp'] / priors['R*'] * ssc['Rjup/Rsun']
                tmjd = priors[pln]['t0']
                if tmjd > 2400000.5:
                    tmjd -= 2400000.5
                    pass
                fixedpars = {}
                if priors[pln]['inc'] == 90.0:
                    fixedpars['inc'] = priors[pln]['inc']
                    pass
                nodes = []
                nodeshape = []
                prior_ranges = {}
                prior_center = {}
                # MCMC
                with pymc.Model():
                    # RP/RS
                    pymcrprs = pymc.Uniform(
                        'rprs', lower=rpors / 2e0, upper=rpors * 2e0
                    )
                    prior_ranges['rprs'] = [rpors / 2e0, 2e0 * rpors]
                    prior_center['rprs'] = rpors
                    nodes.append(pymcrprs)
                    nodeshape.append(1)
                    # TKNOT
                    pymctknot = pymc.Uniform(
                        'tknot',
                        lower=tmjd + 1e1 * priors[pln]['t0_lowerr'],
                        upper=tmjd + 1e1 * priors[pln]['t0_uperr'],
                    )
                    prior_ranges['t0'] = [
                        tmjd + 1e1 * priors[pln]['t0_lowerr'],
                        tmjd + 1e1 * priors[pln]['t0_uperr'],
                    ]
                    prior_center['t0'] = tmjd
                    nodes.append(pymctknot)
                    nodeshape.append(1)
                    # INCLINATION
                    if 'inc' not in fixedpars:
                        incl = priors[pln]['inc']
                        if incl > 90:
                            incl = 180.0 - incl
                            pass
                        pymcinc = pymc.Uniform(
                            'inc',
                            lower=max(
                                incl + 1e3 * priors[pln]['inc_lowerr'], 0.0
                            ),
                            upper=min(
                                incl + 1e3 * priors[pln]['inc_uperr'], 90.0
                            ),
                        )
                        prior_ranges['inc'] = [
                            max(incl + 1e3 * priors[pln]['inc_lowerr'], 0.0),
                            min(incl + 1e3 * priors[pln]['inc_uperr'], 90.0),
                        ]
                        prior_center['inc'] = incl
                        nodes.append(pymcinc)
                        nodeshape.append(1)
                        pass
                    # RSTAR
                    if priors['M*'] > 0.7:
                        pymcrstar = pymc.Uniform(
                            'Rstar',
                            lower=priors['R*'] + 3e1 * priors['R*_lowerr'],
                            upper=priors['R*'] + 3e1 * priors['R*_uperr'],
                        )
                        prior_ranges['Rstar'] = [
                            priors['R*'] + 1e1 * priors['R*_lowerr'],
                            priors['R*'] + 1e1 * priors['R*_uperr'],
                        ]
                        prior_center['Rstar'] = priors['R*']
                        nodes.append(pymcrstar)
                        nodeshape.append(1)
                        pass
                    else:
                        fixedpars['Rstar'] = priors['R*']
                        pass

                    # INSTRUMENT MODEL - ALWAYS LAST
                    # GMR: T0 SHOULD HAVE BEEN NAILED DOWN BY NOW BUT NOT RS
                    # BOOSTING TO 4
                    selectfit = np.abs(np.array(whtsep)) > (1.0 + 4 * rpors)
                    # This will cause things to break if for whatever reasons
                    # selecfit is empty
                    if np.sum(selectfit) < int(rtp['transit_imo'].value()) + 2:
                        selectfit = np.abs(np.array(whtsep)) > (1.0 + rpors)
                        pass
                    # Note for later:
                    # If the second is still empty we should jump the boat
                    nodeshape.append(int(rtp['transit_imo'].value()))

                    # CONTEXT
                    dctxupdt()
                    dctxupdt(
                        dct={
                            'ecc': priors[pln]['ecc'],
                            'lclds': lclds,
                            'period': priors[pln]['period'],
                            'sma': priors[pln]['sma'],
                            'smaors': priors[pln]['sma']
                            / priors['R*']
                            / ssc['Rsun/AU'],
                            'time': np.array(whttim),
                            'tmjd': tmjd,
                            'visits': nrm['data'][pln]['visits'][det],
                            'ginc': priors[pln]['inc'],
                            'fixedpars': fixedpars,
                            'mcmcdat': wht,
                            'mcmcsig': whterr,
                            'modelwrapper': 'whitelight',
                            'observatory': 'JWST',
                            'nodeshape': nodeshape,
                            'selectfit': np.array([True] * len(wht)),
                            'LETHE': LETHE,
                            'ref_IM': np.nanmean(np.array(whttim)[selectfit]),
                        },
                        freeze=True,
                    )

                    # IM PRIORS (AFTER CONTEXT)
                    params = lm.Parameters()
                    for coef in np.arange(int(rtp['transit_imo'].value())):
                        params.add('c' + str(int(coef)), value=1.0)
                        pass
                    lmout = lm.minimize(
                        cheatim,
                        params,
                        args=(
                            np.array(whttim)[selectfit],
                            np.array(wht)[selectfit],
                        ),
                    )
                    allcenim = [lmout.params[k].value for k in lmout.params]
                    allstdim = [lmout.params[k].stderr for k in lmout.params]
                    # if debug:
                    #    plt.figure()
                    #    plt.plot(np.array(whttim)[selectfit], np.array(wht)[selectfit])
                    #    plt.plot(whttim, orbitalim(whttim, allcenim))
                    #    plt.show()
                    #    pass
                    for ic, coef in enumerate(
                        np.arange(int(rtp['transit_imo'].value()))
                    ):
                        thslbl = 'IM' + str(int(coef))
                        pymcim = pymc.Uniform(
                            thslbl,
                            lower=allcenim[ic] - 10.0 * allstdim[ic],
                            upper=allcenim[ic] + 10.0 * allstdim[ic],
                        )
                        prior_ranges[thslbl] = [
                            allcenim[ic] - 10.0 * allstdim[ic],
                            allcenim[ic] + 10.0 * allstdim[ic],
                        ]
                        prior_center[thslbl] = allcenim[ic]
                        nodes.append(pymcim)
                        pymcim = None
                        pass
                    TensorModel = TensorShell()

                    def LogLH(_, nodes):
                        '''
                        GMR: Fill in model tensor shell
                        '''
                        return TensorModel(nodes)

                    # GMR: CustomDist will only take a list that has consistent dims,
                    # hence the use of flatnodes
                    _ = pymc.CustomDist(
                        "likelihood",
                        nodes,
                        observed=wht,
                        logp=LogLH,
                    )
                    log.info('>--< WHITELIGHT SAMPLER: Metropolis >--')
                    sampler = pymc.Metropolis()
                    log.info('>-- MCMC nodes: %s', str(prior_center.keys()))
                    chnlng = int(rtp['transit_whitelight_chainlen'].value())
                    if debug:
                        chnlng = int(1e2)
                        pass
                    trace = pymc.sample(
                        chnlng,
                        cores=4,
                        tune=int(chnlng / 2),
                        compute_convergence_checks=False,
                        step=sampler,
                        progressbar=verbose,
                    )
                    pass
                mctrace = {}
                for k in [n.name for n in nodes]:
                    mctrace[k] = np.array(trace['posterior'][k]).flatten()
                    pass
                instmodel = np.array(
                    orbitalim(
                        whttim,
                        [
                            np.median(di[-1])
                            for di in mctrace.items()
                            if di[0].startswith('IM')
                        ],
                    )
                )
                bestlc = (
                    np.array(
                        orbital(*[np.median(di[-1]) for di in mctrace.items()])
                    )
                    / instmodel
                )
                flatwht = np.array(wht) / instmodel
                if verbose:
                    mclbl = list(mctrace)
                    mcarr = np.array([v for _, v in mctrace.items()])
                    corner.corner(
                        mcarr.T,
                        quantiles=[0.16, 0.5, 0.84],
                        levels=(
                            0.393,
                            0.675,
                        ),
                        labels=mclbl,
                        label_kwargs={"fontsize": 20},
                    )
                    plt.figure(figsize=(12, 9))
                    plt.title(
                        pln + ': ' + det + ' [' + vis + ']',
                        fontsize=20,
                    )
                    plt.errorbar(
                        whttim, flatwht, yerr=whterr, fmt='o', alpha=0.5
                    )
                    plt.plot(
                        np.array(whttim)[np.argsort(whttim)],
                        bestlc[np.argsort(whttim)],
                        lw=3,
                    )
                    plt.tick_params(labelsize=18)
                    plt.show()
                    pass
                out['data'][pln][det][vis]['mctrace'] = mctrace
                out['data'][pln][det][vis]['lcmodel'] = bestlc
                out['data'][pln][det][vis]['flatwht'] = flatwht
                out['data'][pln][det][vis]['inmodel'] = instmodel
                out['data'][pln][det][vis]['ref_IM'] = dctxt['ref_IM']
                pass
            out['STATUS'].append(True)
            pass
        pass
    return True


def ldtl(T, M, G, mumin, mumax, set_type="set1"):
    '''
    S. GRUSNIS:LaDy of The Lake
    Limb darkening coefficients computation using
    MPS-ATLAS Library:Witzke et al. 2021, Kostogryz et al. 2022
    [I]:T:[FLOAT]:stellar temperature in [K] 3500 to 9000
    [I]:M:[FLOAT]:stellar metallicity in [dex] -5 to 1.5
    [I]:G:[FLOAT]:stellar gravity in log10[cm.s-2] 3.0 to 5.0
    [I]:mumin:[ARRAY]:min(bandpass) in microns
    [I]:mumax:[ARRAY]:max(bandpass) in microns
    [OPT]:set_type:stellar grid type i.e. 'set1' or 'set2'
    [O]:[ARRAY,ARRAY,ARRAY,ARRAY]:4 LDs same array length than mumin and mumax
    '''

    # MPS-ATLAS UTILS from Kostogryzet al. 2022
    class ReadData:
        '''
        Kostogryzet al. 2022
        https://edmond.mpg.de/dataset.xhtml?persistentId=doi:10.17617/3.NJ56TR
        '''

        def read_model_atmosphere(self, mh, teff, logg, set_type):
            '''
            https://edmond.mpg.de/dataset.xhtml?persistentId=doi:10.17617/3.NJ56TR
            '''
            file_name = f"{stllib}/{set_type}/MH{mh}/teff{teff}/logg{logg}/mpsa_model_atmosphere.dat"
            return np.genfromtxt(file_name, skip_header=2, skip_footer=23)

        def read_clv_spectra(self, mh, teff, logg, set_type):
            '''
            https://edmond.mpg.de/dataset.xhtml?persistentId=doi:10.17617/3.NJ56TR
            '''
            file_name = f"{stllib}/{set_type}/MH{mh}/teff{teff}/logg{logg}/mpsa_intensity_spectra.dat"
            data = np.loadtxt(file_name, skiprows=2)
            return data[:, 0], data[:, 1:]

        def read_disk_integrated_spectra(self, mh, teff, logg, set_type):
            '''
            https://edmond.mpg.de/dataset.xhtml?persistentId=doi:10.17617/3.NJ56TR
            '''
            file_name = f"{stllib}/{set_type}/MH{mh}/teff{teff}/logg{logg}/mpsa_flux_spectra.dat"
            return np.loadtxt(file_name, skiprows=1, unpack=True)

        def read_mu_positions(self, mh, teff, logg, set_type):
            '''
            https://edmond.mpg.de/dataset.xhtml?persistentId=doi:10.17617/3.NJ56TR
            '''
            file_name = f"{stllib}/{set_type}/MH{mh}/teff{teff}/logg{logg}/mpsa_intensity_spectra.dat"
            with open(file_name, "r", encoding="utf-8") as f:
                data = f.readlines()
            muval = data[1].split()[2:]
            return np.array(muval).astype(float)

        pass

    # LIMB DARKENING MODEL
    def ldotl(mu, claret, cexts=None, pws=None):
        '''
        S. Grusnis
        mu: cos(theta)
        claret: 4 NL Claret coefficients associated to pws
        Generalisation of nonlinearld to arbitrary powers
        pws = [0.5, 1., 1.5, 2.] 4NL Claret et al., 2000
        https://articles.adsabs.harvard.edu/pdf/2000A%26A...363.1081C
        cexts = [0., 0., 0., 0.] Additionnal coefficients for extended law
        Extended = 4NL + sum_i(uexts[i] * mu**(2*pws[i]) * ln(mu))
        '''
        if pws is None:
            pws = [0.5, 1.0, 1.5, 2.0]
            pass
        if cexts is None:
            cexts = [0.0, 0.0, 0.0, 0.0]
            pass
        mmu = np.array([mu]).T
        zeroout = np.array(mu) <= 0
        mmu[mmu <= 0] = np.nan
        mclaret = np.array(claret)
        mcexts = np.array(cexts)
        mpws = np.array(pws)
        cmodel = mclaret * (1e0 - mmu**mpws)
        gmodel = mcexts * mmu ** (2.0 * mpws) * np.log(mmu)
        model = 1e0 - np.nansum(cmodel + gmodel, axis=1)
        model[zeroout] = 0.0
        return model

    # LMFIT MODEL
    def ldotlldx(params, x, data=None, weights=None):
        gamma1 = params['gamma1'].value
        gamma2 = params['gamma2'].value
        gamma3 = params['gamma3'].value
        gamma4 = params['gamma4'].value
        p1 = params['p1'].value
        p2 = params['p2'].value
        p3 = params['p3'].value
        p4 = params['p4'].value
        model = ldotl(
            x, [gamma1, gamma2, gamma3, gamma4], cexts=[p1, p2, p3, p4]
        )
        if data is None:
            return model
        if weights is None:
            return data - model
        return (data - model) / weights

    mhgrid = np.loadtxt(os.path.join(stllib, 'grid_mh.txt'))
    teffgrid = np.loadtxt(os.path.join(stllib, 'grid_teff.txt'))
    logggrid = np.loadtxt(os.path.join(stllib, 'grid_logg.txt'))
    # Nearest Neighbor, no interpolation
    mh_input = mhgrid[np.abs(mhgrid - M).argmin()]
    teff_input = int(teffgrid[np.abs(teffgrid - T).argmin()])
    logg_input = logggrid[np.abs(logggrid - G).argmin()]

    # output_data = "disk_integrated_spectra"
    data = ReadData()
    wln, spectra = data.read_clv_spectra(
        mh_input, teff_input, logg_input, set_type
    )
    mu = data.read_mu_positions(mh_input, teff_input, logg_input, set_type)

    # LOOP OVER WAVELENGTHS BINS
    allfav = []
    for thismumin, thismumax in zip(mumin, mumax):
        # Units for original wavelengths provided by MPSA are assumed to be in nm
        # based on data selection explanation in Witzke et al. 2021
        # (doi: 10.1051/0004-6361/202140275). Sub-section 4.7: Speed-Up and Portability.
        mumin_nm = thismumin * 1e3
        mumax_nm = thismumax * 1e3
        mu_min = wln[np.abs(wln - mumin_nm).argmin()]
        mu_max = wln[np.abs(wln - mumax_nm).argmin()]
        select = (wln >= mu_min) & (wln <= mu_max)
        spec = np.mean(spectra[select], axis=0)
        test = spec / np.max(spec)
        allouts = []
        params = None
        params = lm.Parameters()
        params.add('p1', value=0.0)
        params.add('p2', value=0.0)
        params.add('p3', value=0.0)
        params.add('p4', value=0.0)
        params.add('gamma1', value=2.5e-1)
        params.add('gamma2', value=2.5e-1)
        params.add('gamma3', value=2.5e-1)
        params.add('gamma4', value=2.5e-1)
        allouts.append(lm.minimize(ldotlldx, params, args=(mu, test)))
        allres = []
        alllds = []
        for to in allouts:
            alllds.append(
                [
                    to.params['gamma1'].value,
                    to.params['gamma2'].value,
                    to.params['gamma3'].value,
                    to.params['gamma4'].value,
                    to.params['p1'].value,
                    to.params['p2'].value,
                    to.params['p3'].value,
                    to.params['p4'].value,
                ]
            )
            allres.append(
                np.sum(
                    spec
                    - np.max(spec)
                    * ldotl(mu, alllds[-1][:4], cexts=alllds[-1][4:])
                )
            )
            pass
        allfav.append(alllds[0])
        pass
    allfav = np.array(allfav).T
    return allfav


def whitelight(
    nrm,
    fin,
    out,
    ext,
    selftype,
    multiwl,
    runtime_params,
    chainlen=int(1e4),
    verbose=False,
    parentprior=False,
):
    '''
    G. ROUDIER: Orbital parameters recovery
    '''
    priors = fin['priors'].copy()
    planetloop = [
        thisp
        for thisp in map(chr, range(97, 123))
        if thisp in nrm['data'].keys()
    ]
    for p in planetloop:
        rpors = priors[p]['rp'] / priors['R*'] * ssc['Rjup/Rsun']
        visits = nrm['data'][p]['visits']
        orbits = nrm['data'][p]['orbits']
        time = nrm['data'][p]['time']
        photnoise = nrm['data'][p]['photnoise']
        wave = nrm['data'][p]['wave']
        nspec = nrm['data'][p]['nspec']
        sep = nrm['data'][p]['z']
        phase = nrm['data'][p]['phase']
        out['data'][p] = {}
        out['data'][p]['nspec'] = nspec
        out['data'][p]['wave'] = wave
        out['data'][p]['visits'] = visits
        out['data'][p]['orbits'] = orbits
        allwhite = []
        allerrwhite = []
        flatminww = []
        flatmaxww = []
        for index, _v in enumerate(visits):
            white = []
            errwhite = []
            for w, s, e in zip(wave[index], nspec[index], photnoise[index]):
                select = np.isfinite(s)
                if True in select:
                    white.append(np.nanmean(s[select]))
                    errwhite.append(
                        np.nanmedian(e[select]) / np.sqrt(np.nansum(select))
                    )
                    pass
                else:
                    white.append(np.nan)
                    errwhite.append(np.nan)
                    pass
                flatminww.append(min(w[select]))
                flatmaxww.append(max(w[select]))
                pass
            allwhite.append(white)
            allerrwhite.append(errwhite)
            pass
        flaterrwhite = []
        for r in allerrwhite:
            flaterrwhite.extend(r)
        flaterrwhite = np.array(flaterrwhite)
        flatwhite = []
        for w in allwhite:
            flatwhite.extend(w)
        flatwhite = np.array(flatwhite)
        flatz = []
        for z in sep:
            flatz.extend(z)
        flatz = np.array(flatz)
        flatphase = []
        for ph in phase:
            flatphase.extend(ph)
        flatphase = np.array(flatphase)
        allwwmin = min(flatminww)
        allwwmax = max(flatmaxww)
        renorm = np.nanmean(flatwhite[abs(flatz) > 1e0 + rpors])
        flatwhite /= renorm
        flaterrwhite /= renorm
        allwhite = [np.array(aw) / renorm for aw in allwhite]
        allerrwhite = [np.array(aew) / renorm for aew in allerrwhite]
        out['data'][p]['allwhite'] = allwhite
        out['data'][p]['phase'] = phase
        out['data'][p]['flatphase'] = flatphase
        # LIMB DARKENING ---------------------------------------------
        if selftype in ['transit']:
            whiteld = createldgrid(
                [allwwmin],
                [allwwmax],
                priors,
                segmentation=int(10),
            )
            g1, g2, g3, g4 = whiteld['LD']
            pass
        else:
            g1, g2, g3, g4 = [[0], [0], [0], [0]]
            pass
        out['data'][p]['whiteld'] = [g1[0], g2[0], g3[0], g4[0]]
        # TTV --------------------------------------------------------
        ttv = []
        for index, v in enumerate(visits):
            select = (abs(sep[index]) < (1e0 + rpors)) & (
                abs(sep[index]) > (1e0 - rpors)
            )
            if True in select:
                ttv.append(v)
            pass
        # PRIORS -----------------------------------------------------
        tmjd = priors[p]['t0']
        if tmjd > 2400000.5:
            tmjd -= 2400000.5
            pass
        if p in multiwl['data'].keys():
            allttvfltrs = np.array(multiwl['data'][p]['allttvfltrs'])
            if ext in allttvfltrs:
                ttvmask = allttvfltrs == ext
                alltknot = [
                    np.median(multiwl['data'][p]['mctrace']['dtk__' + str(i)])
                    for i, cond in enumerate(ttvmask)
                    if cond
                ]
                pass
            else:
                alltknot = []
                pass
            pass
        else:
            alltknot = []
            pass
        period = priors[p]['period']
        ecc = priors[p]['ecc']
        inc = priors[p]['inc']
        smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
        ootstd = np.nanstd(flatwhite[abs(flatz) > 1e0 + rpors])
        taurprs = 1e0 / (rpors * 1e-2) ** 2
        ttrdur = np.arcsin((1e0 + rpors) / smaors)
        trdura = priors[p]['period'] * ttrdur / np.pi
        mintscale = []
        maxtscale = []
        for i, tvs in enumerate(time):
            mintscale.append(np.nanmin(abs(np.diff(np.sort(tvs)))))
            for o in set(orbits[i]):
                maxtscale.append(
                    np.nanmax(tvs[orbits[i] == o])
                    - np.nanmin(tvs[orbits[i] == o])
                )
                pass
            pass
        # INSTRUMENT MODEL PRIORS --------------------------------------------------------
        tauvs = 1e0 / ((1e-2 / trdura) ** 2)
        tauvi = 1e0 / (ootstd**2)
        selectfit = np.isfinite(flatwhite)
        tauwhite = 1e0 / ((np.nanmedian(flaterrwhite)) ** 2)
        if tauwhite == 0:
            tauwhite = 1e0 / (ootstd**2)
            pass
        shapevis = max(2, len(visits))
        if p in multiwl['data'].keys():
            if 'inc' in multiwl['data'][p]['mctrace']:
                inc = np.median(multiwl['data'][p]['mctrace']['inc'])
                pass
            else:
                inc = priors[p]['inc']
                pass
            pass
        else:
            inc = priors[p]['inc']
            pass
        nodes = []
        nodeshape = []
        fixedpars = {}
        fixedpars['inc'] = inc
        fixedpars['ttv'] = alltknot

        # Set up priors for if parentprior is true
        # if selftype in ['transit'] and 'G141-SCAN' in ext:
        #    oslope_alpha = 0.004633620507894198
        #    oslope_beta = 0.012556238027618398
        #    vslope_alpha = -0.0013980054382670398
        #    vslope_beta = 0.0016336714834115414
        #    oitcp_alpha = 1.0000291019498646
        #    oitcp_beta = 7.176342068341074e-05
        # elif selftype in ['transit'] and 'G430L-STARE' in ext:
        #    oslope_alpha = 0.04587012155603797
        #    oslope_beta = 0.03781489933244744
        #    vslope_alpha = -0.0006729851708645652
        #    vslope_beta = 0.008957326101096843
        #    oitcp_alpha = 0.9999462758123321
        #    oitcp_beta = 0.0001556495709041709
        # elif selftype in ['transit'] and 'G750L-STARE' in ext:
        #    oslope_alpha = 0.027828748287645484
        #    oslope_beta = 0.02158079144341918
        #    vslope_alpha = 0.0012904512219440258
        #    vslope_beta = 0.004194712807907309
        #    oitcp_alpha = 1.0000037868438292
        #    oitcp_beta = 4.845142445585787e-05
        # else:  # Handle estimation for non-optimized instrumentation
        #    # Lorentzian beta parameter is not directly analogous
        #    # to standard deviation but is approximately so
        #    vslope_alpha = 0e0
        #    vslope_beta = (1 / tauvs) ** 0.5
        #    oslope_alpha = 0e0
        #    oslope_beta = (1 / tauvs) ** 0.5
        #    oitcp_alpha = 1e0
        #    oitcp_beta = (1 / tauvi) ** 0.5
        # PYMC --------------------------------------------------------------------------
        prior_ranges = {}
        prior_center = {}
        with pymc.Model():
            rprs = pymc.TruncatedNormal(
                'rprs',
                mu=rpors,
                tau=taurprs,
                lower=rpors / 2e0,
                upper=2e0 * rpors,
            )
            prior_ranges['rprs'] = [rpors / 2e0, 2e0 * rpors]
            prior_center['rprs'] = rpors
            nodes.append(rprs)
            nodeshape.append(1)
            if parentprior:
                allvslope = None
                alloslope = None
                alloitcp = None
                pass
            # GMR: Too Dangerous and certainly not rigorous
            #    # use parent distr fitted Lorentzians (also called Cauchy)
            #    allvslope = pymc.Cauchy(
            #        'vslope',
            #        alpha=vslope_alpha,
            #        beta=vslope_beta,
            #        shape=shapevis,
            #    )
            #    alloslope = pymc.Cauchy(
            #        'oslope',
            #        alpha=oslope_alpha,
            #        beta=oslope_beta,
            #        shape=shapevis,
            #    )
            #    alloitcp = pymc.Cauchy(
            #        'oitcp', alpha=oitcp_alpha, beta=oitcp_beta, shape=shapevis
            #    )
            else:
                allvslope = pymc.TruncatedNormal(
                    'vslope',
                    mu=0e0,
                    tau=tauvs,
                    lower=-3e-2 / trdura,
                    upper=3e-2 / trdura,
                    shape=shapevis,
                )
                for i in range(shapevis):
                    prior_ranges['vslope__' + str(i)] = [
                        -0.02 / trdura,
                        0.02 / trdura,
                    ]
                    prior_center['vslope__' + str(i)] = 0e0
                    pass
                nodes.extend(allvslope)
                nodeshape.append(shapevis)

                alloslope = pymc.Normal(
                    'oslope', mu=0e0, tau=tauvs, shape=shapevis
                )
                for i in range(shapevis):
                    # GMR: Normal distribution with sigma = sqrt(tauvs**-1)
                    prior_ranges['oslope__' + str(i)] = [
                        -0.02 / trdura,
                        0.02 / trdura,
                    ]
                    prior_center['oslope__' + str(i)] = 0e0
                    pass
                nodes.extend(alloslope)
                nodeshape.append(shapevis)

                alloitcp = pymc.Normal(
                    'oitcp', mu=1e0, tau=tauvi, shape=shapevis
                )

                for i in range(shapevis):
                    # GMR: Normal distribution with sigma = sqrt(tauvi**-1)
                    prior_ranges['oitcp__' + str(i)] = [
                        1 - 2 * ootstd,
                        1 + 2 * ootstd,
                    ]
                    prior_center['oitcp__' + str(i)] = 1e0
                    pass
                nodes.extend(alloitcp)
                nodeshape.append(shapevis)
                pass
            # CONTEXT UPDATE
            dctxupdt()
            dctxupdt(
                dct={
                    'observatory': 'HST',
                    'modelwrapper': 'whitelight',
                    'orbp': priors[p],
                    'ecc': ecc,
                    'g1': g1,
                    'g2': g2,
                    'g3': g3,
                    'g4': g4,
                    'orbits': orbits,
                    'period': period,
                    'selectfit': selectfit,
                    'smaors': smaors,
                    'time': time,
                    'tmjd': tmjd,
                    'ttv': ttv,
                    'ginc': inc,
                    'gttv': alltknot,
                    'visits': visits,
                    'fixedpars': fixedpars,
                    'mcmcdat': flatwhite[selectfit],
                    'mcmcsig': 1e0 / np.sqrt(tauwhite),
                    'nodeshape': nodeshape,
                },
                freeze=True,
            )
            # FIXED ORBITAL SOLUTION
            TensorModel = TensorShell()

            def LogLH(_, nodes):
                '''
                GMR: Fill in model tensor shell
                '''
                return TensorModel(nodes)

            # GMR: CustomDist will only take a list that has consistent dims,
            # hence the use of flatnodes
            _ = pymc.CustomDist(
                "likelihood",
                nodes,
                observed=flatwhite[selectfit],
                logp=LogLH,
            )
            if runtime_params.sliceSampler:
                log.info('>-- WHITELIGHT SAMPLER: Slice --<')
                sampler = pymc.Slice()
            else:
                log.info('>-- WHITELIGHT SAMPLER: Metropolis --<')
                sampler = pymc.Metropolis()
            log.info('>-- MCMC nodes: %s', str(prior_center.keys()))
            trace = pymc.sample(
                chainlen,
                cores=4,
                tune=int(chainlen / 2),
                compute_convergence_checks=False,
                step=sampler,
                progressbar=verbose,
            )
            mcpost = pymc.stats.summary(trace)
            pass
        mctrace = {}
        for key in prior_center:
            tracekeys = key.split('__')
            tracetable = trace.posterior[tracekeys[0]].values
            if len(tracekeys) > 1:
                tracetable = np.transpose(tracetable)[int(tracekeys[1])]
                mctrace[key] = np.transpose(tracetable)
                pass
            else:
                mctrace[key] = tracetable
                pass
            pass
        postlc = []
        postim = []
        postsep = []
        postphase = []
        postflatphase = []
        modelphase = []
        modellc = []
        omtk = ctxt.tmjd
        inclination = ctxt.ginc
        for i, v in enumerate(visits):
            # Problem - sometimes ttv exists but alltknot undefined. ok?
            #  (new conditional added to deal with this)
            if v in ttv:
                if ttv.index(v) < len(alltknot):
                    omtk = float(alltknot[ttv.index(v)])
                    pass
                else:
                    omtk = tmjd
                    pass
                pass
            else:
                omtk = tmjd
                pass
            postz, postph = tm.time2z(
                time[i],
                inclination,
                omtk,
                smaors,
                period,
                ecc,
            )
            if selftype in ['eclipse']:
                postph[postph < 0] = postph[postph < 0] + 1e0
                pass
            postsep.extend(postz)
            postphase.append(postph)
            postflatphase.extend(postph)
            postlc.extend(
                tldlc(
                    abs(postz),
                    np.nanmedian(mctrace['rprs']),
                    g1=g1[0],
                    g2=g2[0],
                    g3=g3[0],
                    g4=g4[0],
                )
            )
            postim.append(
                timlc(
                    time[i],
                    orbits[i],
                    vslope=np.nanmedian(mctrace[f'vslope__{i}']),
                    vitcp=1e0,
                    oslope=np.nanmedian(mctrace[f'oslope__{i}']),
                    oitcp=np.nanmedian(mctrace[f'oitcp__{i}']),
                )
            )
            pass
        # finding the min/max time over all visits doesn't work
        #  you end up covering the time between visits,
        # with not enough points during transit
        # instead, make a series of times covering each transit/visit
        # and then concatenate them
        # mintime = 1.e10
        # maxtime = -1.e10
        # for times in time:
        #    mintime = np.min([mintime,np.min(times)])
        #    maxtime = np.max([maxtime,np.max(times)])
        # modeltimes = np.linspace(mintime-0.05, maxtime+0.05, num=1000)
        modeltimes = []
        for times in time:
            mintime = np.min(times)
            maxtime = np.max(times)
            modeltimes_thisVisit = np.linspace(
                mintime - 0.05, maxtime + 0.05, num=1000
            )
            modeltimes.extend(list(modeltimes_thisVisit))
        postz, postph = tm.time2z(
            np.array(modeltimes),
            inclination,
            tmjd,
            smaors,
            period,
            ecc,
        )
        modelphase.extend(postph)
        modellc.extend(
            tldlc(
                abs(postz),
                np.nanmedian(mctrace['rprs']),
                g1=g1[0],
                g2=g2[0],
                g3=g3[0],
                g4=g4[0],
            )
        )
        out['data'][p]['postlc'] = postlc
        out['data'][p]['postim'] = postim
        out['data'][p]['postsep'] = postsep
        out['data'][p]['postphase'] = postphase
        out['data'][p]['postflatphase'] = postflatphase
        out['data'][p]['modelphase'] = modelphase
        out['data'][p]['modellc'] = modellc
        out['data'][p]['mcpost'] = mcpost
        out['data'][p]['mctrace'] = mctrace
        out['data'][p]['tauwhite'] = tauwhite

        newdata = []
        for d in out['data'][p]['allwhite']:
            newdata.extend(d)
            pass
        newdata = np.array(newdata)
        residuals = newdata - postlc  # raw data - model

        def sample_dist(distribution, num_samples, bw_adjust=0.35):
            interval = np.linspace(min(distribution), max(distribution), 1000)
            fit = gaussian_kde(distribution, bw_method=bw_adjust)(interval)
            samples = random.choices(interval, fit, k=num_samples)
            return samples, interval, fit

        all_sims = []
        for i in range(100):
            samples, _, _ = sample_dist(residuals, len(newdata), bw_adjust=0.05)
            simulated_raw_data = np.array(postlc) + np.array(samples)
            all_sims.append(simulated_raw_data)
            pass
        out['data'][p]['simulated'] = all_sims
        # certain targets the simulated data will be empty bc they're not gaussian

        # Something strange is going on with those plots
        # out['data'][p]['plot_corner'] = plot_corner(
        #    mctrace,
        #    prior_ranges,
        #    p,
        #    savetodisk=False,
        # )
        out['data'][p]['plot_lc'] = lightcurves(
            out['data'][p], p, mergesv=False, verbose=verbose
        )
        out['data'][p]['plot_corner'] = simplecorner(mctrace, verbose=verbose)
        out['data'][p]['plot_pp'] = postpriors(
            mctrace, prior_center, nodes, verbose=verbose
        )
        out['STATUS'].append(True)
        pass
    return True


# ----------------------- --------------------------------------------
# -- TRANSIT LIMB DARKENED LIGHT CURVE -- ----------------------------
def tldlc(
    z,
    rprs,
    g1=0.0,
    g2=0.0,
    g3=0.0,
    g4=0.0,
    g5=0.0,
    g6=0.0,
    g7=0.0,
    g8=0.0,
    model="LETHE",
):
    '''
    G. ROUDIER: Light curve model
    We do not wanna break former calls but it has to be changed at some point
    g1...g8 in a single vector
    z: Separation in [R*]
    rprs: Planetary radius in [R*]
    g1...g4: Limb darkening coefficients
    g5...g8: Sophia Grusnis extented model
    C. BERNARDIN: LETHE Light Curve Model
    method: LETHE, occulted flux calculated through interpolation
            Numerical integration otherwise
    interpolator: List of 8 interpolators for LETHE method if the one
                  from ctxt is None
    nint: Integral into discrete sum number of bins
    '''
    # GMR: Make that a flexible light curve model that doesnt have to bath
    # in all the nerdy excalibur nonsense for external people who just wanna use it
    # as a package someday
    if 'LETHE' in model:
        interpolators_list = sys.modules[__name__].ctxt.LETHE
        occulted = occultation(
            z, rprs, g1, g2, g3, g4, g5, g6, g7, g8, interpolators_list
        )
        ldlc = 1.0 - occulted
        pass
    else:
        nint = int(8**2)
        ldlc = np.zeros(z.size)
        xin = z.copy() - rprs
        xin[xin < 0e0] = 0e0
        xout = z.copy() + rprs
        xout[xout > 1e0] = 1e0
        select = xin > 1e0
        if True in select:
            ldlc[select] = 1e0
            pass
        inldlc = []
        xint = np.linspace(1e0, 0e0, nint)
        znot = z.copy()[~select]
        xinnot = np.arccos(xin[~select])
        xoutnot = np.arccos(xout[~select])
        xrs = np.array([xint]).T * (xinnot - xoutnot) + xoutnot
        xrs = np.cos(xrs)
        diffxrs = np.diff(xrs, axis=0)
        extxrs = np.zeros((xrs.shape[0] + 1, xrs.shape[1]))
        extxrs[1:-1, :] = xrs[1:, :] - diffxrs / 2.0
        extxrs[0, :] = xrs[0, :] - diffxrs[0] / 2.0
        extxrs[-1, :] = xrs[-1, :] + diffxrs[-1] / 2.0
        occulted = vecoccs(znot, extxrs, rprs)
        diffocc = np.diff(occulted, axis=0)
        si = vecistar(xrs, g1, g2, g3, g4, g5, g6, g7, g8)
        drop = np.sum(diffocc * si, axis=0)
        inldlc = 1.0 - drop
        ldlc[~select] = np.array(inldlc)

    return ldlc


# --------------------------------------- ----------------------------
# -- STELLAR OCCULTATION LAW -- --------------------------------------
def occultation(
    z,
    rprs,
    g1,
    g2,
    g3,
    g4,
    g5,
    g6,
    g7,
    g8,
    interpolators_list,
    a1=0.5,
    a2=1.0,
    a3=1.5,
    a4=2.0,
    a5=1.0,
    a6=2.0,
    a7=3.0,
    a8=4.0,
):

    outld = np.zeros(z.shape)

    if interpolators_list is not None:
        select = z < 1.0 + rprs

        # Interpolators
        f_G_0_25 = interpolators_list[0]
        f_G_0_50 = interpolators_list[1]
        f_G_0_75 = interpolators_list[2]
        f_G_1_00 = interpolators_list[3]
        f_F_0_50 = interpolators_list[4]
        f_F_1_00 = interpolators_list[5]
        f_F_1_50 = interpolators_list[6]
        f_F_2_00 = interpolators_list[7]

        # contribution computation
        s1 = g1 * f_G_0_25(z[select], rprs, grid=False)
        s2 = g2 * f_G_0_50(z[select], rprs, grid=False)
        s3 = g3 * f_G_0_75(z[select], rprs, grid=False)
        s4 = g4 * f_G_1_00(z[select], rprs, grid=False)
        s5 = -g5 * f_F_0_50(z[select], rprs, grid=False)
        s6 = -g6 * f_F_1_00(z[select], rprs, grid=False)
        s7 = -g7 * f_F_1_50(z[select], rprs, grid=False)
        s8 = -g8 * f_F_2_00(z[select], rprs, grid=False)

        # normalization computation
        ldnorm = (
            (
                -a1 * g1 / 2e0 / (2e0 + a1)
                - a2 * g2 / 2e0 / (2e0 + a2)
                - a3 * g3 / 2e0 / (2e0 + a3)
                - a4 * g4 / 2e0 / (2e0 + a4)
                + g5 / (a5 + 2e0) ** 2
                + g6 / (a6 + 2e0) ** 2
                + g7 / (a7 + 2e0) ** 2
                + g8 / (a8 + 2e0) ** 2
                + 5e-1
            )
            * 2e0
            * np.pi
        )

        # surface crossing between star and planet
        surface = circle_intersection_area(1.0, rprs, z[select])

        # total occulted flux
        outld[select] = (
            surface * (1e0 - (g1 + g2 + g3 + g4))
            + s1
            + s2
            + s3
            + s4
            + s5
            + s6
            + s7
            + s8
        ) / ldnorm

    return outld


# --------------------------------------- ----------------------------
# -- CIRCLE INTERSECTION AREA -- -------------------------------------
def circle_intersection_area(r1, r2, d):
    """
    r1 : radius of circle 1
    r2 : radius of circle 2
    d :  distance between centers
    Intersection area of 2 circles of radius r1 and r2
    separated a distance between centers of d.
    """

    S = np.zeros(d.shape)

    # total intersection
    select_2 = d <= abs(r1 - r2)
    S[select_2] = np.pi * min(r1, r2) ** 2

    # partial intersection
    term1 = r1**2 * np.acos(
        (d[~select_2] ** 2 + r1**2 - r2**2) / (2 * d[~select_2] * r1)
    )
    term2 = r2**2 * np.acos(
        (d[~select_2] ** 2 + r2**2 - r1**2) / (2 * d[~select_2] * r2)
    )
    term3 = 0.5 * np.sqrt(
        (-d[~select_2] + r1 + r2)
        * (d[~select_2] + r1 - r2)
        * (d[~select_2] - r1 + r2)
        * (d[~select_2] + r1 + r2)
    )
    S[~select_2] = term1 + term2 - term3

    return S


# --------------------------------------- ----------------------------
# -- STELLAR EXTINCTION LAW -- ---------------------------------------
def vecistar(
    xrs,
    g1,
    g2,
    g3,
    g4,
    g5,
    g6,
    g7,
    g8,
    a1=0.5,
    a2=1.0,
    a3=1.5,
    a4=2.0,
    a5=1.0,
    a6=2.0,
    a7=3.0,
    a8=4.0,
):
    '''
    G. ROUDIER: Stellar surface extinction model
    '''
    ldnorm = (
        (
            -a1 * g1 / 2e0 / (2e0 + a1)
            - a2 * g2 / 2e0 / (2e0 + a2)
            - a3 * g3 / 2e0 / (2e0 + a3)
            - a4 * g4 / 2e0 / (2e0 + a4)
            + g5 / (a5 + 2e0) ** 2
            + g6 / (a6 + 2e0) ** 2
            + g7 / (a7 + 2e0) ** 2
            + g8 / (a8 + 2e0) ** 2
            + 5e-1
        )
        * 2e0
        * np.pi
    )

    select = xrs < 1e0
    mu = np.zeros(xrs.shape)
    mu[select] = xrs[select]
    mu[select] = (1e0 - xrs[select] ** 2) ** (1e0 / 2e0)
    s1 = g1 * (1e0 - mu**a1)
    s2 = g2 * (1e0 - mu**a2)
    s3 = g3 * (1e0 - mu**a3)
    s4 = g4 * (1e0 - mu**a4)

    s5 = np.zeros(xrs.shape)
    s6 = np.zeros(xrs.shape)
    s7 = np.zeros(xrs.shape)
    s8 = np.zeros(xrs.shape)
    s5[select] = g5 * mu[select] ** a5 * np.log(mu[select])
    s6[select] = g6 * mu[select] ** a6 * np.log(mu[select])
    s7[select] = g7 * mu[select] ** a7 * np.log(mu[select])
    s8[select] = g8 * mu[select] ** a8 * np.log(mu[select])

    outld = (1e0 - (s1 + s2 + s3 + s4 + s5 + s6 + s7 + s8)) / ldnorm
    return outld


# ---------------------------- ---------------------------------------
# -- STELLAR SURFACE OCCULTATION -- ----------------------------------
def vecoccs(z, xrs, rprs):
    '''
    G. ROUDIER: Stellar surface occulation model
    '''
    out = np.zeros(xrs.shape)
    vecxrs = xrs.copy()
    selx = vecxrs > 0e0
    veczsel = np.array([z.copy()] * xrs.shape[0])
    veczsel[veczsel < 0e0] = 0e0
    select1 = (vecxrs <= rprs - veczsel) & selx
    select2 = (vecxrs >= rprs + veczsel) & selx
    select = (~select1) & (~select2) & selx
    zzero = veczsel == 0e0
    if True in select1 & zzero:
        out[select1 & zzero] = np.pi * (np.square(vecxrs[select1 & zzero]))
        pass
    if True in select2 & zzero:
        out[select2 & zzero] = np.pi * (rprs**2)
        pass
    if True in select & zzero:
        out[select & zzero] = np.pi * (rprs**2)
        pass
    if True in select1 & ~zzero:
        out[select1 & ~zzero] = np.pi * (np.square(vecxrs[select1 & ~zzero]))
        pass
    if True in select2:
        out[select2 & ~zzero] = np.pi * (rprs**2)
        pass
    if True in select & ~zzero:
        redxrs = vecxrs[select & ~zzero]
        redz = veczsel[select & ~zzero]
        s1 = (np.square(redz) + np.square(redxrs) - rprs**2) / (
            2e0 * redz * redxrs
        )
        s1[s1 > 1e0] = 1e0
        s2 = (np.square(redz) + rprs**2 - np.square(redxrs)) / (
            2e0 * redz * rprs
        )
        s2[s2 > 1e0] = 1e0
        fs3 = -redz + redxrs + rprs
        ss3 = redz + redxrs - rprs
        ts3 = redz - redxrs + rprs
        os3 = redz + redxrs + rprs
        s3 = fs3 * ss3 * ts3 * os3
        zselect = s3 < 0e0
        if True in zselect:
            s3[zselect] = 0e0
        out[select & ~zzero] = (
            np.square(redxrs) * np.arccos(s1)
            + (rprs**2) * np.arccos(s2)
            - (5e-1) * np.sqrt(s3)
        )
        pass
    return out


# --------------------------------- ----------------------------------
# -- CREATE LD GRID -- -----------------------------------------------
def createldgrid(
    minmu,
    maxmu,
    orbp,
    ldmodel='nonlinear',
    phoenixmin=1e-1,
    segmentation=int(10),
):
    '''
    G. ROUDIER: Wrapper around LDTK downloading tools
    LDTK: Parviainen et al. https://github.com/hpparvi/ldtk
    '''
    tstar = orbp['T*']
    terr = np.sqrt(abs(orbp['T*_uperr'] * orbp['T*_lowerr']))
    fehstar = orbp['FEH*']
    feherr = np.sqrt(abs(orbp['FEH*_uperr'] * orbp['FEH*_lowerr']))
    loggstar = orbp['LOGG*']
    loggerr = np.sqrt(abs(orbp['LOGG*_uperr'] * orbp['LOGG*_lowerr']))
    # log.info('>-- Temperature: %s +/- %s', str(tstar), str(terr))
    # log.info('>-- Metallicity: %s +/- %s', str(fehstar), str(feherr))
    # log.info('>-- Surface Gravity: %s +/- %s', str(loggstar), str(loggerr))
    niter = int(len(minmu) / segmentation) + 1
    allcl = None
    allel = None
    out = {}
    avmu = [np.mean([mm, xm]) for mm, xm in zip(minmu, maxmu)]
    for i in np.arange(niter):
        loweri = i * segmentation
        upperi = (i + 1) * segmentation
        if i == (niter - 1):
            upperi = len(avmu)
        munm = 1e3 * np.array(avmu[loweri:upperi])
        munmmin = 1e3 * np.array(minmu[loweri:upperi])
        munmmax = 1e3 * np.array(maxmu[loweri:upperi])
        filters = [
            BoxcarFilter(str(mue), mun, mux)
            for mue, mun, mux in zip(munm, munmmin, munmmax)
        ]
        sc = LDPSetCreator(
            teff=(tstar, terr),
            logg=(loggstar, loggerr),
            z=(fehstar, feherr),
            filters=filters,
        )
        ps = sc.create_profiles(nsamples=int(1e4))
        itpfail = False
        for testprof in ps.profile_averages:
            if np.all(~np.isfinite(testprof)):
                itpfail = True
            pass
        icounter = 0
        while itpfail:
            icounter += 1
            # ldtk bug : crashes if there are no stellar model wavelengths inside the given range
            # if it fails, expand the wavelength range a bit until a model grid point falls inside
            deltamunm = icounter * (munmmax - munmmin) / 10
            # print('icounter deltamunm',icounter,deltamunm, munmmin, munmmax)
            filters = [
                BoxcarFilter(
                    str(munm), munmmin - deltamunm, munmmax + deltamunm
                )
            ]

            sc = LDPSetCreator(
                teff=(tstar, terr),
                logg=(loggstar, loggerr),
                z=(fehstar, feherr),
                filters=filters,
            )
            ps = sc.create_profiles(nsamples=int(1e4))
            itpfail = False
            for testprof in ps.profile_averages:
                if np.all(~np.isfinite(testprof)):
                    itpfail = True
                pass
            pass
            if icounter > 10:
                log.warning(
                    '>-- PROBLEM: limb darkening loop doesnt converge after wider wavebin!'
                )

                # adding another loop for two troublemakers - WASP-19 and WASP-52
                icounter = 0
                filters = [
                    BoxcarFilter(str(mue), mun, mux)
                    for mue, mun, mux in zip(munm, munmmin, munmmax)
                ]
                while itpfail:
                    icounter += 1
                    # tstar = tstar + 1
                    # print('TRYING OUT A NEW TSTAR',tstar)
                    terr *= 1.05
                    loggerr *= 1.05
                    feherr *= 1.05
                    # print('TRYING OUT A NEW TERR,LOGGERR,FEHERR',terr)
                    sc = LDPSetCreator(
                        teff=(tstar, terr),
                        logg=(loggstar, loggerr),
                        z=(fehstar, feherr),
                        filters=filters,
                    )
                    ps = sc.create_profiles(nsamples=int(1e4))
                    itpfail = False
                    for testprof in ps.profile_averages:
                        if np.all(~np.isfinite(testprof)):
                            itpfail = True
                        pass
                    pass
                    if icounter > 10:
                        log.warning(
                            '>-- ERROR: limb darkening loop still does not converge!'
                        )
                        break
        cl, el = ldx(
            ps.profile_mu,
            ps.profile_averages,
            ps.profile_uncertainties,
            mumin=phoenixmin,
            model=ldmodel,
        )
        if allcl is None:
            allcl = cl
        else:
            allcl = np.concatenate((allcl, cl), axis=0)
        if allel is None:
            allel = el
        else:
            allel = np.concatenate((allel, el), axis=0)
        pass
    allel[allel > 1.0] = 0.0
    allel[~np.isfinite(allel)] = 0.0
    out['MU'] = avmu
    out['LD'] = allcl.T
    out['ERR'] = allel.T
    # for i, _m in enumerate(allcl.T):
    #     log.info('>-- LD%s: %s +/- %s',
    #                str(int(i)), str(float(allcl.T[i])), str(float(allel.T[i])))
    return out


# -------------------- -----------------------------------------------
# -- LDX -- ----------------------------------------------------------
def ldx(psmu, psmean, psstd, mumin=1e-1, model='nonlinear'):
    '''
    G. ROUDIER: Limb darkening coefficient retrievial on PHOENIX GRID models,
    OPTIONAL mumin set up on HAT-P-41 stellar class
    '''
    mup = np.array(psmu).copy()
    prfs = np.array(psmean).copy()
    sprfs = np.array(psstd).copy()
    nwave = prfs.shape[0]
    select = mup > mumin
    fitmup = mup[select]
    fitprfs = prfs[:, select]
    fitsprfs = sprfs[:, select]
    cl = []
    el = []
    params = lm.Parameters()
    params.add('gamma1', value=1e-1)
    params.add('gamma2', value=5e-1)
    params.add('gamma3', value=1e-1)
    params.add('gamma4', expr='1 - gamma1 - gamma2 - gamma3')
    for iwave in np.arange(nwave):
        select = fitsprfs[iwave] == 0e0
        if True in select:
            fitsprfs[iwave][select] = 1e-10
        if model == 'linear':
            params['gamma1'].value = 0
            params['gamma1'].vary = False
            params['gamma3'].value = 0
            params['gamma3'].vary = False
            params['gamma4'].value = 0
            params['gamma4'].vary = False
            out = lm.minimize(
                lnldx, params, args=(fitmup, fitprfs[iwave], fitsprfs[iwave])
            )
            cl.append([out.params['gamma1'].value])
            el.append([out.params['gamma1'].stderr])
            pass
        if model == 'quadratic':
            params['gamma1'].value = 0
            params['gamma1'].vary = False
            params['gamma3'].value = 0
            params['gamma3'].vary = False
            out = lm.minimize(
                qdldx, params, args=(mup, prfs[iwave], sprfs[iwave])
            )
            cl.append([out.params['gamma1'].value, out.params['gamma2'].value])
            el.append(
                [out.params['gamma1'].stderr, out.params['gamma2'].stderr]
            )
            pass
        if model == 'nonlinear':
            out = lm.minimize(
                nlldx, params, args=(fitmup, fitprfs[iwave], fitsprfs[iwave])
            )
            cl.append(
                [
                    out.params['gamma1'].value,
                    out.params['gamma2'].value,
                    out.params['gamma3'].value,
                    out.params['gamma4'].value,
                ]
            )
            el.append(
                [
                    out.params['gamma1'].stderr,
                    out.params['gamma2'].stderr,
                    out.params['gamma3'].stderr,
                    out.params['gamma4'].stderr,
                ]
            )
            pass
        pass
    return np.array(cl), np.array(el)


# --------- ----------------------------------------------------------
# -- LNLDX -- --------------------------------------------------------
def lnldx(params, x, data=None, weights=None):
    '''
    G. ROUDIER: Linear law
    '''
    gamma1 = params['gamma1'].value
    model = LinearModel.evaluate(x, [gamma1])
    if data is None:
        return model
    if weights is None:
        return data - model
    return (data - model) / weights


# ----------- --------------------------------------------------------
# -- QDLDX -- --------------------------------------------------------
def qdldx(params, x, data=None, weights=None):
    '''
    G. ROUDIER: Quadratic law
    '''
    gamma1 = params['gamma1'].value
    gamma2 = params['gamma2'].value
    model = QuadraticModel.evaluate(x, [gamma1, gamma2])
    if data is None:
        return model
    if weights is None:
        return data - model
    return (data - model) / weights


# ----------- --------------------------------------------------------
# -- NLLDX -- --------------------------------------------------------
def nlldx(params, x, data=None, weights=None):
    '''
    G. ROUDIER: Non Linear law
    '''
    gamma1 = params['gamma1'].value
    gamma2 = params['gamma2'].value
    gamma3 = params['gamma3'].value
    gamma4 = params['gamma4'].value
    model = NonlinearModel.evaluate(
        x, np.array([gamma1, gamma2, gamma3, gamma4])
    )
    if data is None:
        return model
    if weights is None:
        return data - model
    return (data - model) / weights


# ----------- --------------------------------------------------------
# -- INSTRUMENT MODEL -- ---------------------------------------------
def timlc(vtime, orbits, vslope=0e0, vitcp=1e0, oslope=0e0, oitcp=1e0):
    '''
    G. ROUDIER: WFC3 intrument model
    '''
    xout = vtime - np.mean(vtime)
    vout = vslope * xout + vitcp
    vouteval = vout
    oslopeeval = oslope
    oitcpeval = oitcp
    oout = np.ones(vouteval.size)
    for o in set(np.sort(orbits)):
        select = np.array(orbits) == o
        otime = xout[select] - np.mean(xout[select])
        olin = oslopeeval * otime + oitcpeval
        oout[select] = olin
        pass
    return vout * oout


# -- RAMP MODEL -- ---------------------------------------------------
def hstramp(params, rtime, data=None):
    '''
    G. ROUDIER: HST breathing model
    '''
    louttime = np.array(rtime) - np.mean(rtime)
    ramptime = (louttime - np.min(louttime)) * (36e2) * (24e0)  # SECONDS
    lout = params['oslope'].value * louttime + params['oitcp'].value
    ramp = 1e0 - np.exp(
        -(ramptime + (1e1) ** params['ologdelay'].value)
        / ((1e1) ** params['ologtau'].value)
    )
    out = None
    if data is None:
        out = ramp * lout
    else:
        select = np.isfinite(data)
        if True in select:
            out = data[select] - (ramp[select] * lout[select])
        pass
    return out


# ---------------- ---------------------------------------------------
# -- SPECTRUM -- -----------------------------------------------------
def spectrumversion():
    '''
    G. ROUDIER: Neutral outlier rej/inpaint
    Whitelight +/- 5Hs instead of Previous +/- 1PN
    LDX robust to infinitely small errors + spectral binning boost
    R. Estrela: 1.2.0 lowing down the resolution of G430L
    N. Huber-Feely: 1.2.1 Add saving of trace to SV
    K. PEARSON: 1.2.2 JWST NIRISS
    R ESTRELA: 1.3.0 Merged Spectra Capability
    GMR: 1.4.0 Added jwstspectrum()
    A. Tokadjian: 1.4.1 added photon noise
    '''
    return dawgie.VERSION(1, 4, 1)


def jwstspectrum(
    out,
    nrm,
    fin,
    wht,
    rtp,
    verbose=False,
    debug=False,
    donotuse=False,
    bntst=1,
    chnwnd='',
):
    '''
    GMR: JWST Spectral Light Curve Fit
    [I/O]:out:[transit.states.SpectrumSV()]
          out['data'][p]:[DICT]:output/planet
          ... TBD
    [I]:nrm:[transit.states.NormSV()]:transit.core.norm_jwst.__doc__
    [I]:fin:[system.states.PriorsSV()]
    [I]:wht:[transit.states.WhiteLightSV()]:transit.core.jwstwl.__doc__
    [I]:rtp:[runtime.states.StatusSV()]
    [OPT]:verbose:[BOOL]:plots
    [OPT]:debug:[BOOL]:channel plots and engineering chain length
    [OPT]:donotuse:[BOOL]:lmfit for light curves
    [OPT]:bntst:[INT]:Number of channels per spectral bin
    '''

    LETHE = None
    if rtp['transit_limbdarkening_lethe']:
        # LETHE
        z_grid = np.load(LETHE_dir + "/parameters/z_grid.npy")
        rprs_grid = np.load(LETHE_dir + "/parameters/rprs_grid.npy")
        grid_names = [
            '/grid_G/0.25.npy',
            '/grid_G/0.5.npy',
            '/grid_G/0.75.npy',
            '/grid_G/1.0.npy',
            '/grid_F/0.5.npy',
            '/grid_F/1.0.npy',
            '/grid_F/1.5.npy',
            '/grid_F/2.0.npy',
        ]

        LETHE = []
        for name in grid_names:
            grid = np.load(LETHE_dir + name)
            interpolator = RectBivariateSpline(z_grid, rprs_grid, grid)
            LETHE.append(interpolator)
            pass
        pass

    spr = fin['priors'].copy()
    for pln in nrm['data']:
        log.info('>--< Planet %s >', pln)
        out['data'][pln] = {}
        for det in nrm['data'][pln]['nspec']:
            log.info('>----< %s >', det)
            out['data'][pln][det] = {}
            for vis in nrm['data'][pln]['nspec'][det]:
                log.info('>------< Visit %s >', vis)
                out['data'][pln][det][vis] = {}
                trd = np.argsort(nrm['data'][pln]['time'][det][vis])
                zndata = nrm['data'][pln]['nspec'][det][vis].copy() - 1e0
                noise = np.nanstd(
                    zndata[
                        np.abs(zndata)
                        < np.nanpercentile(
                            abs(zndata), rtp['transit_spectrum_reject'].value()
                        )
                    ]
                )
                whttrc = wht['data'][pln][det][vis]['mctrace']
                rpors = np.nanmedian(whttrc['rprs'])
                # OUTLIERS REJECTION
                zndata[
                    abs(zndata)
                    > rtp['transit_spectrum_threshold'].value() * noise
                ] = np.nan
                zndata = 1e0 + zndata[trd].T
                # add electron counts in same time sorting and shape as spectra
                electron_count = nrm['data'][pln]['electron_count'][det][vis][
                    trd
                ].T.copy()
                electron_count[~np.isfinite(zndata)] = np.nan
                if debug:
                    tsp = '-'
                    fig = plt.figure(figsize=(12, 9))
                    _ = fig.add_subplot(111)
                    plt.title(pln + tsp + det + tsp + vis, fontsize=20)
                    im = plt.imshow(
                        zndata,
                        vmin=1e0
                        - rpors**2
                        - rtp['transit_spectrum_threshold'].value() * noise,
                        vmax=1e0
                        + rtp['transit_spectrum_threshold'].value() * noise,
                        aspect='auto',
                    )
                    plt.tick_params(axis='both', labelsize=18)
                    cbar = fig.colorbar(im)
                    cbar.ax.tick_params(labelsize=18)
                    plt.show()
                    pass
                ndsc = 0
                spc = []
                spcerr = []
                photon_errors = []
                wvl = []
                trc = []
                dta = []
                bmd = []
                tst = nrm['data'][pln]['time'][det][vis][trd]
                zst = nrm['data'][pln]['z'][det][vis][trd]
                allwvl = np.median(nrm['data'][pln]['wave'][det][vis], axis=0)
                dltwvl = np.nanmedian(np.diff(allwvl))
                # REBIN
                if bntst > 1:
                    newzndata = []
                    newcounts = []
                    newallwvl = []
                    bnndx = 0
                    bnnmx = len(zndata)
                    while bnndx < bnnmx:
                        bnndxlmt = min(bnndx + bntst, bnnmx)
                        if not np.all(
                            ~np.isfinite(
                                np.mean(zndata[bnndx:bnndxlmt], axis=0)
                            )
                        ):
                            newzndata.append(
                                np.nanmean(zndata[bnndx:bnndxlmt], axis=0)
                            )
                            newcounts.append(
                                np.nansum(
                                    electron_count[bnndx:bnndxlmt], axis=0
                                )
                            )
                            newallwvl.append(np.mean(allwvl[bnndx:bnndxlmt]))
                            pass
                        bnndx += bntst
                        pass
                    newdltwvl = np.nanmedian(np.diff(newallwvl))
                    if not np.isfinite(newdltwvl):
                        newdltwvl = np.max(dltwvl) - np.min(dltwvl)
                    allwvl = np.array(newallwvl)
                    dltwvl = newdltwvl
                    zndata = np.array(newzndata)
                    electron_count = np.array(newcounts)
                    electron_count[~np.isfinite(zndata)] = np.nan
                    pass
                # --< GMR SPEED UP FOR TESTS
                # GMR: I dont like this, get rid of it as soon as tests are done
                # or code it properly
                if chnwnd:
                    if 'NRS1' in det:
                        zndata = zndata[-2:]
                        electron_count = electron_count[-2:]
                        allwvl = allwvl[-2:]
                        pass
                    elif 'NRS2' in det:
                        if 'SO2' in chnwnd:
                            minchnwnd = 3.9
                            maxchnwnd = 4.2
                            pass
                        else:
                            minchnwnd = 1.0
                            maxchnwnd = 10.0
                            pass
                        wvlwnd = (allwvl > minchnwnd) & (allwvl < maxchnwnd)
                        zndata = zndata[wvlwnd]
                        electron_count = electron_count[wvlwnd]
                        allwvl = allwvl[wvlwnd]
                        pass
                    pass
                # >--
                znderr = np.nanstd(
                    zndata.T[abs(zst) > (1e0 + 2e0 * rpors)], axis=0
                )
                argsdict = {
                    'progbar': verbose and not debug,
                    'progsizemax': 35,
                    'lbllen': 20,
                    'proginprompt': True,
                }
                progbar = nerdclub.Progressbar(
                    argsdict, det + ' ' + vis, zndata
                )
                # Fully in transit, exclude ingress and egress.
                in_transit = np.abs(zst) < (1.0 - rpors)
                # Out-of-transit baseline
                out_of_transit = np.abs(zst) > (1.0 + 2.0 * rpors)
                for chn, slc in enumerate(zndata):
                    slc[
                        np.abs(1e0 - slc)
                        > rtp['transit_spectrum_threshold'].value() * noise
                    ] = np.nan
                    # ERROR ESTIMATED ON DATA
                    transiting = (
                        np.sum(np.isfinite(slc[np.abs(zst) < 1]))
                        > rtp['transit_spectrum_ntm'].value()
                    )
                    if (
                        np.sum(np.isfinite(slc)) > np.sum(~np.isfinite(slc))
                    ) and transiting:
                        if not verbose and debug:
                            log.info('>--------< %s / %s >', chn, len(zndata))
                        if debug:
                            plt.figure(figsize=(12, 9))
                            plt.title(pln + tsp + det + tsp + vis, fontsize=20)
                            plt.plot(tst, slc, 'o')
                            plt.tick_params(axis='both', labelsize=18)
                            plt.show()
                            pass
                        # Exclude integrations rejected from this channel
                        counts = np.where(
                            np.isfinite(slc), electron_count[chn], np.nan
                        )
                        # Counts in and out of transit
                        counts_in = np.nansum(counts[in_transit])
                        counts_out = np.nansum(counts[out_of_transit])
                        if counts_in > 0 and counts_out > 0:
                            photon_error = np.sqrt(
                                1.0 / counts_in + 1.0 / counts_out
                            )  # rel error
                        else:
                            photon_error = np.nan
                        # GRUSNIS LD
                        ldcoefs = ldtl(
                            spr['T*'],
                            spr['FEH*'],
                            spr['LOGG*'],
                            [allwvl[chn] - dltwvl / 2.0],
                            [allwvl[chn] + dltwvl / 2.0],
                        )
                        lclds = [c[0] for c in ldcoefs]
                        # FIXED PARAMS
                        fxp = {}
                        fxp['tknot'] = np.nanmedian(whttrc['tknot'])
                        if 'inc' in whttrc:
                            ginc = np.nanmedian(whttrc['inc'])
                            pass
                        else:
                            ginc = spr[pln]['inc']
                            pass
                        fxp['inc'] = ginc
                        nodes = []
                        nodeshape = []
                        prior_ranges = {}
                        prior_center = {}
                        # PRIORS
                        with pymc.Model():
                            pymcrprs = pymc.Uniform(
                                'rprs', lower=rpors / 2e0, upper=rpors * 2e0
                            )
                            prior_ranges['rprs'] = [rpors / 2e0, 2e0 * rpors]
                            prior_center['rprs'] = rpors
                            nodes.append(pymcrprs)
                            nodeshape.append(1)
                            # INSTRUMENT MODEL - ALWAYS LAST
                            allcenim = [
                                np.nanmedian(whttrc[t])
                                for t in whttrc
                                if t.startswith('IM')
                            ]
                            allstdim = [
                                np.nanstd(whttrc[t])
                                for t in whttrc
                                if t.startswith('IM')
                            ]
                            for ic, coef in enumerate(
                                np.arange(int(rtp['transit_imo'].value()))
                            ):
                                thslbl = 'IM' + str(int(coef))
                                pymcim = pymc.Normal(
                                    thslbl,
                                    mu=allcenim[ic],
                                    tau=1e0 / (allstdim[ic] ** 2),
                                )
                                prior_ranges[thslbl] = [
                                    allcenim[ic] - 3.0 * allstdim[ic],
                                    allcenim[ic] + 3.0 * allstdim[ic],
                                ]
                                prior_center[thslbl] = allcenim[ic]
                                nodes.append(pymcim)
                                pymcim = None
                                pass
                            nodeshape.append(int(rtp['transit_imo'].value()))
                            # CONTEXT
                            ssz, _ = tm.time2z(
                                tst[np.isfinite(slc)],
                                fxp['inc'],
                                fxp['tknot'],
                                spr[pln]['sma'] / spr['R*'] / ssc['Rsun/AU'],
                                spr[pln]['period'],
                                spr[pln]['ecc'],
                            )
                            dctxupdt()
                            dctxupdt(
                                dct={
                                    'observatory': 'JWST',
                                    'modelwrapper': 'spectrum',
                                    'time': tst[np.isfinite(slc)],
                                    'mcmcdat': slc[np.isfinite(slc)],
                                    'mcmcsig': slc[np.isfinite(slc)] * 0
                                    + znderr[chn],
                                    'nodeshape': nodeshape,
                                    'allz': ssz,
                                    'lclds': lclds,
                                    'LETHE': LETHE,
                                    'ref_IM': wht['data'][pln][det][vis][
                                        'ref_IM'
                                    ],
                                },
                                freeze=True,
                            )
                            # PYMC SHELL
                            TensorModel = TensorShell()

                            def LogLH(_, nodes):
                                '''
                                GMR: Fill in model tensor shell
                                '''
                                return TensorModel(nodes)

                            _ = pymc.CustomDist(
                                "likelihood",
                                nodes,
                                observed=ctxt.mcmcdat,
                                logp=LogLH,
                            )
                            sampler = pymc.Metropolis()
                            if not verbose:
                                log.info('>-- SPECTRUM SAMPLER: Metropolis')
                                log.info(
                                    '>-- MCMC nodes: %s',
                                    str(prior_center.keys()),
                                )
                                pass
                            if donotuse:
                                params = None
                                params = lm.Parameters()
                                for n in nodes:
                                    params.add(
                                        n.name,
                                        value=prior_center[n.name],
                                        min=prior_ranges[n.name][0],
                                        max=prior_ranges[n.name][1],
                                    )
                                    pass
                                lmout = lm.minimize(
                                    truanderie,
                                    params,
                                    args=(ctxt.time, ctxt.mcmcdat),
                                    method='cg',
                                )
                                mctrace = {}
                                for n in nodes:
                                    mctrace[n.name] = np.random.normal(
                                        loc=lmout.params[n.name].value,
                                        scale=znderr[chn],
                                        size=10000,
                                    )
                                    pass
                                pass
                            else:
                                chainlen = int(
                                    rtp['transit_spectrum_chainlen'].value()
                                )
                                if debug or verbose:
                                    chainlen = int(100)
                                    pass
                                trace = pymc.sample(
                                    chainlen,
                                    cores=4,
                                    tune=int(chainlen / 2),
                                    compute_convergence_checks=False,
                                    step=sampler,
                                    progressbar=debug,
                                )
                                mctrace = {}
                                for k in [n.name for n in nodes]:
                                    mctrace[k] = np.array(
                                        trace['posterior'][k]
                                    ).flatten()
                                    pass
                                pass
                            pass
                        bestlc = np.array(
                            lcmodel(
                                *[np.median(di[-1]) for di in mctrace.items()]
                            )
                        )
                        if debug and (chainlen > 1000):
                            mclbl = list(mctrace)
                            mcarr = np.array([v for _, v in mctrace.items()])
                            corner.corner(
                                mcarr.T,
                                quantiles=[0.16, 0.5, 0.84],
                                levels=(
                                    0.393,
                                    0.675,
                                ),
                                labels=mclbl,
                                label_kwargs={"fontsize": 20},
                            )
                            plt.figure(figsize=(12, 9))
                            plt.title(
                                pln + ': ' + det + ' [' + vis + ']',
                                fontsize=20,
                            )
                            plt.errorbar(
                                ctxt.time,
                                ctxt.mcmcdat,
                                yerr=ctxt.mcmcdat * 0 + znderr[chn],
                                fmt='o',
                                alpha=0.5,
                            )
                            plt.plot(ctxt.time, bestlc, lw=3)
                            plt.tick_params(labelsize=18)
                            plt.show()
                            pass
                        wvl.append(allwvl[chn])
                        # trc.append(mctrace)
                        spc.append(np.nanmedian(mctrace['rprs']))
                        spcerr.append(np.nanstd(mctrace['rprs']))
                        photon_errors.append(photon_error)
                        dta.append(dctxt['mcmcdat'])
                        bmd.append(bestlc)
                        pass
                    else:
                        ndsc += 1
                        pass
                    progbar.update()
                    pass
                progbar.close()
                out['data'][pln][det][vis]['ES'] = np.array(spc)
                out['data'][pln][det][vis]['ESerr'] = np.array(spcerr)
                out['data'][pln][det][vis]['PHOTON_DEPTH_ERR'] = np.array(
                    photon_errors
                )
                out['data'][pln][det][vis]['MCTRACE'] = trc
                out['data'][pln][det][vis]['WB'] = np.array(wvl)
                out['data'][pln][det][vis]['WBlow'] = (
                    np.array(wvl) - dltwvl / 2.0
                )
                out['data'][pln][det][vis]['WBup'] = (
                    np.array(wvl) + dltwvl / 2.0
                )
                out['data'][pln][det][vis]['LCFIT'] = bmd
                out['data'][pln][det][vis]['LCDATA'] = dta
                out['data'][pln][det][vis]['IGNORED'] = ndsc
                out['STATUS'].append(True)
                pass
            pass
        pass
    return True


def spectrum(
    fin,
    nrm,
    wht,
    out,
    ext,
    selftype,
    rnt,
    verbose=False,
    lcplot=False,
):
    '''
    G. ROUDIER: Exoplanet spectrum recovery
    '''
    priors = fin['priors'].copy()
    planetloop = [p for p in nrm['data'].keys() if nrm['data'][p]['visits']]
    for p in planetloop:
        out['data'][p] = {'LD': []}
        rpors = priors[p]['rp'] / priors['R*'] * ssc['Rjup/Rsun']
        smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
        ttrdur = np.arcsin((1e0 + rpors) / smaors)
        trdura = priors[p]['period'] * ttrdur / np.pi
        vrange = nrm['data'][p]['vrange']
        wave = nrm['data'][p]['wavet']
        waves = nrm['data'][p]['wave']
        nspec = nrm['data'][p]['nspec']
        photnoise = nrm['data'][p]['photnoise']
        if 'G750' in ext:
            wave, _trash = binnagem(wave, 105)  # 150
            wave = np.resize(wave, (1, 105))
            pass
        if 'G430' in ext:
            wave, _trash = binnagem(wave, 121)  # 182
            wave = np.resize(wave, (1, 121))
            pass
        time = nrm['data'][p]['time']
        visits = nrm['data'][p]['visits']
        orbits = nrm['data'][p]['orbits']
        disp = nrm['data'][p]['dispersion']
        im = wht['data'][p]['postim']
        allz = wht['data'][p]['postsep']
        allphase = np.array(wht['data'][p]['postflatphase'])
        whiterprs = np.nanmedian(wht['data'][p]['mctrace']['rprs'])
        allwave = []
        allspec = []
        allim = []
        allpnoise = []
        alldisp = []
        for w, s, i, n, d in zip(waves, nspec, im, photnoise, disp):
            allwave.extend(w)
            allspec.extend(s)
            allim.extend(i)
            allpnoise.extend(n)
            alldisp.extend(d)
            pass
        alldisp = np.array(alldisp)
        allim = np.array(allim)
        allz = np.array(allz)
        if 'STIS' in ext:
            disp = np.median([np.median(np.diff(w)) for w in wave])
            nbin = np.min([len(w) for w in wave])
            wavel = [np.min(w) for w in wave]
            wavec = np.arange(nbin) * disp + np.mean(
                [np.max(wavel), np.min(wavel)]
            )
            lwavec = wavec - disp / 2e0
            hwavec = wavec + disp / 2e0
            pass
        # MULTI VISITS COMMON WAVELENGTH GRID --------------------------------------------
        if 'WFC3' in ext:
            wavec, _t = tplbuild(
                allspec, allwave, vrange, alldisp * 1e-4, medest=True
            )
            wavec = np.array(wavec)
            temp = [np.diff(wavec)[0]]
            temp.extend(np.diff(wavec))
            lwavec = wavec - np.array(temp) / 2e0
            temp = list(np.diff(wavec))
            temp.append(np.diff(wavec)[-1])
            hwavec = wavec + np.array(temp) / 2e0
            pass
        # EXCLUDE PARTIAL LIGHT CURVES AT THE EDGES --------------------------------------
        wavec = wavec[1:-2]
        lwavec = lwavec[1:-2]
        hwavec = hwavec[1:-2]
        # EXCLUDE ALL NAN CHANNELS -------------------------------------------------------
        allnanc = []
        #         for wl, wh in zip(lwavec[0:6], hwavec[0:6]):
        for wl, wh in zip(lwavec, hwavec):
            select = [(w > wl) & (w < wh) for w in allwave]
            if 'STIS' in ext:
                data = np.array(
                    [np.nanmean(d[s]) for d, s in zip(allspec, select)]
                )
                pass
            else:
                data = np.array(
                    [np.median(d[s]) for d, s in zip(allspec, select)]
                )
            if np.all(~np.isfinite(data)):
                allnanc.append(True)
            else:
                allnanc.append(False)
            pass
        lwavec = [lwv for lwv, lln in zip(lwavec, allnanc) if not lln]
        hwavec = [hwv for hwv, lln in zip(hwavec, allnanc) if not lln]
        # LOOP OVER WAVELENGTH BINS ------------------------------------------------------
        out['data'][p]['WB'] = []
        out['data'][p]['WBlow'] = []
        out['data'][p]['WBup'] = []
        out['data'][p]['ES'] = []
        out['data'][p]['ESerr'] = []
        out['data'][p]['LD'] = []
        out['data'][p]['MCPOST'] = []
        out['data'][p]['MCTRACE'] = []
        out['data'][p]['LCFIT'] = []
        out['data'][p]['RSTAR'] = []
        out['data'][p]['rp0hs'] = []
        out['data'][p]['Hs'] = []
        startflag = True
        iwave = 0
        for wl, wh in zip(lwavec, hwavec):
            if verbose:
                iwave += 1
                print('WAVELENGTH LOOP', iwave, len(lwavec))
            select = [(w > wl) & (w < wh) for w in allwave]
            if 'STIS' in ext:
                data = np.array(
                    [np.nanmean(d[s]) for d, s in zip(allspec, select)]
                )
                dnoise = np.array(
                    [
                        (1e0 / np.sum(s)) * np.sqrt(np.nansum((n[s]) ** 2))
                        for n, s in zip(allpnoise, select)
                    ]
                )
                pass
            else:
                data = np.array(
                    [np.nanmean(d[s]) for d, s in zip(allspec, select)]
                )
                dnoise = np.array(
                    [
                        np.nanmedian(n[s]) / np.sqrt(np.nansum(s))
                        for n, s in zip(allpnoise, select)
                    ]
                )
                pass

            valid = np.isfinite(data)
            if selftype in ['transit']:
                try:
                    bld = createldgrid([wl], [wh], priors, segmentation=int(10))
                    pass
                except TypeError:
                    log.warning('>-- INCREASED BIN SIZE')
                    increment = 1e2 * abs(wh - wl)
                    bld = createldgrid(
                        [wl - increment],
                        [wh + increment],
                        priors,
                        segmentation=int(10),
                    )
                    pass
                g1, g2, g3, g4 = bld['LD']
                pass
            else:
                g1, g2, g3, g4 = [[0], [0], [0], [0]]
                pass
            out['data'][p]['LD'].append([g1[0], g2[0], g3[0], g4[0]])
            model = tldlc(
                abs(allz),
                whiterprs,
                g1=g1[0],
                g2=g2[0],
                g3=g3[0],
                g4=g4[0],
                model='numint',
            )
            if lcplot:
                plt.figure()
                plt.title(str(int(1e3 * np.mean([wl, wh]))) + ' nm')
                plt.plot(allphase[valid], data[valid] / allim[valid], 'o')
                plt.plot(allphase[valid], model[valid], '^')
                plt.xlabel('Orbital phase')
                plt.show()
                pass
            sscmks = syscore.ssconstants(mks=True)
            eqtemp = priors['T*'] * np.sqrt(
                priors['R*'] * sscmks['Rsun/AU'] / (2.0 * priors[p]['sma'])
            )
            # ANOTHER PROBLEM - the pressure grid should come from runtime probably
            pgrid = np.arange(
                np.log(10.0) - 15.0, np.log(10.0) + 15.0 / 100, 15.0 / 99
            )
            pgrid = np.exp(pgrid)
            pressure = pgrid[::-1]

            # CAREFUL  need an option here to use TEA() instead of crbce()
            # log.warning('FUTURE: update transit.spectrum to use TEA chemistry')
            # ALSO: looks like this is inside of wavelength loop. move it outside I think
            mixratio, _, fH2, fHe = crbutil.crbce(pressure, eqtemp)
            mmw, fH2, fHe = crbutil.getmmw(
                mixratio, protosolar=False, fH2=fH2, fHe=fHe
            )
            mmw = mmw * cst.m_p  # [kg]
            Hs = (
                cst.Boltzmann
                * eqtemp
                / (mmw * 1e-2 * (10.0 ** float(priors[p]['logg'])))
            )  # [m]
            Hs = Hs / (priors['R*'] * sscmks['Rsun'])
            tauvs = 1e0 / ((1e-2 / trdura) ** 2)
            ootstd = np.nanstd(data[abs(allz) > (1e0 + whiterprs)])
            tauvi = 1e0 / (ootstd**2)
            # tauwbdata = 1e0 / dnoise**2
            prwidth = 2e0 * Hs
            prcenter = whiterprs
            # PYMC
            shapevis = max(2, len(visits))
            nodes = []
            nodeshape = []
            prior_ranges = {}
            prior_center = {}
            with pymc.Model():
                # RP/RS
                if startflag:
                    lowstart = whiterprs - 5e0 * Hs
                    lowstart = np.max(lowstart, 0)
                    upstart = whiterprs + 5e0 * Hs
                    rprs = pymc.Uniform('rprs', lower=lowstart, upper=upstart)
                    prior_ranges['rprs'] = [lowstart, upstart]
                    prior_center['rprs'] = (lowstart + upstart) / 2e0
                    pass
                else:
                    rprs = pymc.Normal(
                        'rprs', mu=prcenter, tau=1e0 / (prwidth**2)
                    )
                    prior_ranges['rprs'] = [
                        prcenter - 2 * prwidth,
                        prcenter + 2 * prwidth,
                    ]
                    prior_center['rprs'] = prcenter
                    pass
                nodes.append(rprs)
                nodeshape.append(1)
                # SYSTEMATICS
                allvslope = pymc.TruncatedNormal(
                    'vslope',
                    mu=0e0,
                    tau=tauvs,
                    lower=-3e-2 / trdura,
                    upper=3e-2 / trdura,
                    shape=shapevis,
                )
                for i in range(shapevis):
                    prior_center['vslope__' + str(i)] = 0
                    pass
                nodes.extend(allvslope)
                nodeshape.append(shapevis)
                alloslope = pymc.Normal(
                    'oslope', mu=0, tau=tauvs, shape=shapevis
                )
                for i in range(shapevis):
                    prior_center['oslope__' + str(i)] = 0
                    pass
                nodes.extend(alloslope)
                nodeshape.append(shapevis)
                alloitcp = pymc.Normal(
                    'oitcp', mu=1e0, tau=tauvi, shape=shapevis
                )
                for i in range(shapevis):
                    prior_center['oitcp__' + str(i)] = 1
                    pass
                nodes.extend(alloitcp)
                nodeshape.append(shapevis)
                # INIT AND UPDATE GLOBALS
                dctxupdt()
                dctxupdt(
                    dct={
                        'observatory': 'HST',
                        'modelwrapper': 'spectrum',
                        'allz': allz,
                        'g1': g1,
                        'g2': g2,
                        'g3': g3,
                        'g4': g4,
                        'orbits': orbits,
                        'smaors': smaors,
                        'time': time,
                        'valid': valid,
                        'visits': visits,
                        'mcmcdat': data[valid],
                        'mcmcsig': dnoise[valid],
                        'nodeshape': nodeshape,
                    },
                    freeze=True,
                )
                # MODEL
                TensorModel = TensorShell()

                def LogLH(_, nodes):
                    '''
                    GMR: Fill in model tensor shell
                    '''
                    return TensorModel(nodes)

                _ = pymc.CustomDist(
                    "likelihood",
                    nodes,
                    observed=data[valid],
                    logp=LogLH,
                )
                # SAMPLING
                chainlen = int(rnt['transit_spectrum_chainlen'].value())
                if verbose:
                    chainlen = int(1e2)

                log.info('>-- SPECTRUM SAMPLER: Metropolis')
                trace = pymc.sample(
                    chainlen,
                    cores=4,
                    tune=int(chainlen / 2),
                    compute_convergence_checks=False,
                    step=pymc.Metropolis(),
                    progressbar=verbose,
                )
                mcpost = pymc.stats.summary(trace)
                pass
            # Exclude first channel with Uniform prior
            if not startflag:
                # save MCMC samples in SV
                mctrace = {}
                mcests = {}
                for (
                    key
                ) in (
                    prior_center
                ):  # mctrace and nodes are not ordered the same way
                    tracekeys = key.split('__')
                    tracetable = trace.posterior[tracekeys[0]].values
                    if len(tracekeys) > 1:
                        tracetable = np.transpose(tracetable)[int(tracekeys[1])]
                        mctrace[key] = np.transpose(tracetable)
                        mcests[key] = np.nanmedian(mctrace[key])
                        pass
                    else:
                        mctrace[key] = tracetable
                        mcests[key] = np.nanmedian(mctrace[key])
                    pass
                # save rprs
                clspvl = np.nanmedian(trace.posterior['rprs'])

                # now produce fitted estimates
                specparams = (
                    mcests['rprs'],
                    [mcests[f'vslope__{i}'] for i in range(len(visits))],
                    [mcests[f'oslope__{i}'] for i in range(len(visits))],
                    [mcests[f'oitcp__{i}'] for i in range(len(visits))],
                )
                _r, avs, aos, aoi = specparams
                allimout = []
                for iv in range(len(visits)):
                    imout = timlc(
                        time[iv],
                        orbits[iv],
                        vslope=avs[iv],
                        vitcp=1e0,
                        oslope=aos[iv],
                        oitcp=aoi[iv],
                    )
                    allimout.extend(imout)
                    pass
                allimout = np.array(allimout)
                lout = tldlc(
                    np.abs(allz),
                    clspvl,
                    g1=g1[0],
                    g2=g2[0],
                    g3=g3[0],
                    g4=g4[0],
                )
                lout = lout * allimout
                lcfit = {
                    'expected': lout[valid],
                    'observed': data[valid],
                    'im': allimout[valid],
                    'phase': allphase[valid],
                    'dnoise': np.nanmedian(dnoise[valid]),
                    'residuals': data[valid] - lout[valid],
                }
                # Spectrum outlier rejection + inpaint with np.nan
                clspvlsaved = clspvl
                if abs(clspvl - whiterprs) > 5e0 * Hs:
                    clspvl = np.nan
                    pass
                out['data'][p]['ES'].append(clspvl)
                out['data'][p]['ESerr'].append(
                    np.nanstd(trace.posterior['rprs'])
                )
                out['data'][p]['MCPOST'].append(mcpost)
                out['data'][p]['MCTRACE'].append(mctrace)
                out['data'][p]['WBlow'].append(wl)
                out['data'][p]['WBup'].append(wh)
                out['data'][p]['WB'].append(np.mean([wl, wh]))
                out['data'][p]['LCFIT'].append(lcfit)
                pass

                # when debugging, show the corner plot, etc
                if verbose:
                    #  CORNER PLOT
                    simplecorner(mctrace, verbose=verbose)

                    #  POSTERIOR HISTOS VS PRIOR
                    postpriors(mctrace, prior_center, nodes, verbose=verbose)

                    #  PLOT LIGHTCURVE for this wavelength (cf whitelight)
                    _ = plt.figure(figsize=(6, 5))

                    # show the data for this wavelength channel as red
                    plt.scatter(
                        allphase,
                        data,
                        marker='o',
                        s=20,
                        ls='None',
                        edgecolors='r',
                        facecolors='None',
                    )
                    # compare the data against the fit depth (also red)
                    plt.plot(
                        [np.min(allphase), np.max(allphase)],
                        [1 - clspvlsaved**2, 1 - clspvlsaved**2],
                        'r:',
                    )
                    #  also show the uncertainties used for mcmcsig
                    plt.errorbar(
                        allphase,
                        data,
                        yerr=dnoise,
                        ls='None',
                        color='r',
                        zorder=1,
                    )
                    # and show the best-fit lightcurve (single wavelength)
                    #  note that expected already includes the instrument model
                    #  to get raw, divide by lcfit['im']
                    orderme = np.argsort(lcfit['phase'])
                    plt.plot(
                        lcfit['phase'][orderme],
                        lcfit['expected'][orderme],
                        # lcfit['expected'][orderme] / lcfit['im'][orderme],
                        'r--',
                        zorder=5,
                    )

                    newdata = []
                    for d in wht['data'][p]['allwhite']:
                        newdata.extend(d)
                    newdata = np.array(newdata)
                    # these uncorrected fluxes are a bit lower
                    plt.plot(allphase, newdata / allim, 'x', c='k')
                    # postlc looks like the same thing as the model
                    # postlc = wht['data'][p]['postlc']
                    # plt.plot(allphase, postlc, '^')

                    # compare the whitelight depth against the average depth
                    plt.plot(
                        [np.min(allphase), np.max(allphase)],
                        [
                            1 - whiterprs**2,
                            1 - whiterprs**2,
                        ],
                        'k:',
                    )
                    # and put on the full whitelight model too
                    orderme = np.argsort(allphase)
                    plt.plot(allphase[orderme], model[orderme], 'k--')
                    plt.show()
                pass
            else:
                startflag = False
                pass
            pass
        # plt.show()

        out['data'][p]['RSTAR'].append(priors['R*'] * sscmks['Rsun'])
        out['data'][p]['Hs'].append(Hs)
        out['data'][p]['Teq'] = eqtemp
        # Wavelength re-ordering for Cerberus
        orderme = np.argsort(out['data'][p]['WB'])
        for keytoord in ['ES', 'ESerr', 'WBlow', 'WBup', 'WB']:
            temparr = np.array(out['data'][p][keytoord])
            out['data'][p][keytoord] = temparr[orderme]
            pass
        # print('final out',out['data'][p])
        # print('final ES',out['data'][p]['ES'])
        # print('final ESerr',out['data'][p]['ESerr'])
        out['STATUS'].append(True)

    return True


# -------------- -----------------------------------------------------
# -- PYMC DETERMINISTIC FUNCTIONS -- ---------------------------------
def orbital(*whiteparams):
    '''
    G. ROUDIER: Orbital model
    '''
    if 'JWST' in ctxt.observatory:  # JWST
        imnodes = whiteparams[-ctxt.nodeshape[-1] :]
        lcnodes = whiteparams[: -ctxt.nodeshape[-1]]
        midtransits = None
        inclination = None
        avs = None
        aos = None
        aoi = None
        r = None
        pass
    elif ('inc' in ctxt.fixedpars) and ('ttv' in ctxt.fixedpars):
        r, avs, aos, aoi = whiteparams
        inclination = ctxt.fixedpars['inc']
        midtransits = ctxt.fixedpars['ttv']
        if ctxt.gttv:
            midtransits = ctxt.gttv
            pass
        imnodes = None
        lcnodes = None
        pass
    elif ('inc' in ctxt.fixedpars) and 'ttv' not in ctxt.fixedpars:
        r, atk, avs, aos, aoi = whiteparams
        inclination = ctxt.fixedpars['inc']
        midtransits = atk
        imnodes = None
        lcnodes = None
        pass
    elif not ('inc' in ctxt.fixedpars) and ('ttv' in ctxt.fixedpars):
        r, icln, avs, aos, aoi = whiteparams
        inclination = icln
        midtransits = ctxt.fixedpars['ttv']
        if ctxt.gttv:
            midtransits = ctxt.gttv
            pass
        imnodes = None
        lcnodes = None
        pass
    elif not (('inc' in ctxt.fixedpars) or ('ttv' in ctxt.fixedpars)):
        r, atk, icln, avs, aos, aoi = whiteparams
        inclination = icln
        midtransits = atk
        imnodes = None
        lcnodes = None
        pass
    else:  # Jump the building
        midtransits = None
        inclination = None
        r = None
        avs = None
        aos = None
        aoi = None
        imnodes = None
        lcnodes = None
        log.error('!!! No parameter passed in orbital() !!!')
        pass
    out = []
    if 'HST' in ctxt.observatory:
        for i, v in enumerate(ctxt.visits):
            omt = ctxt.time[i]
            if v in ctxt.ttv:
                omtk = midtransits[ctxt.ttv.index(v)]
                pass
            else:
                omtk = ctxt.tmjd
                pass
            omz, _pmph = tm.time2z(
                omt,
                inclination,
                omtk,
                ctxt.smaors,
                ctxt.period,
                ctxt.ecc,
            )
            lcout = tldlc(
                abs(omz),
                r,
                g1=ctxt.g1[0],
                g2=ctxt.g2[0],
                g3=ctxt.g3[0],
                g4=ctxt.g4[0],
            )
            imout = timlc(
                omt,
                ctxt.orbits[i],
                vslope=avs[i],
                vitcp=1e0,
                oslope=aos[i],
                oitcp=aoi[i],
            )
            out.extend(lcout * imout)
            pass
        pass
    if 'JWST' in ctxt.observatory:
        if 'inc' in ctxt.fixedpars:
            t2zinc = ctxt.fixedpars['inc']
            pass
        else:
            t2zinc = float(lcnodes[2])
            pass
        if 't0' in ctxt.fixedpars:
            t2zt0 = ctxt.fixedpars['t0']
            pass
        else:
            t2zt0 = float(lcnodes[1])
            pass
        if 'Rstar' in ctxt.fixedpars:
            smm = ctxt.smaors
            pass
        else:
            smm = ctxt.sma / lcnodes[3] / ssc['Rsun/AU']
            pass

        omz, _pmph = tm.time2z(
            ctxt.time,
            t2zinc,
            t2zt0,
            smm,
            ctxt.period,
            ctxt.ecc,
        )
        out = tldlc(
            abs(omz),
            float(lcnodes[0]),
            g1=ctxt.lclds[0],
            g2=ctxt.lclds[1],
            g3=ctxt.lclds[2],
            g4=ctxt.lclds[3],
            g5=ctxt.lclds[4],
            g6=ctxt.lclds[5],
            g7=ctxt.lclds[6],
            g8=ctxt.lclds[7],
        ) * orbitalim(ctxt.time, imnodes)
        pass
    if np.sum(ctxt.selectfit) in [ctxt.selectfit.size]:
        out = list(out)
        pass
    else:
        out = [o for o, s in zip(out, ctxt.selectfit) if s]
        pass
    return out


def orbitalim(ts, imnodes):
    '''
    S.Grusnis, C. Bernardin: JWST instrument model
    [I]:ts:[ARRAY]:time stamps
    [I]:imnodes:[ARRAY]:polynomial coefficients, decreasing powers
    [O]:[ARRAY]:polynomial evaluation
    '''
    coeffs = [float(c) for c in imnodes]
    p = np.poly1d(coeffs)
    if ctxt.ref_IM is not None:
        out = p(ts - ctxt.ref_IM)
    else:
        out = p(ts - np.nanmean(ts))
    return out


def cheatim(params, x, data=None, weights=None):
    '''
    GMR: LMFit function for JWST IM
    '''
    allc = [params[k].value for k in params]
    model = orbitalim(x, allc)
    if data is None:
        return model
    if weights is None:
        return data - model
    return (data - model) / weights


def lcmodel(*specparams):
    '''
    G. ROUDIER: Spectral light curve model
    '''
    out = None
    if 'HST' in ctxt.observatory:
        r, avs, aos, aoi = specparams
        allimout = []
        for iv in range(len(ctxt.visits)):
            imout = timlc(
                ctxt.time[iv],
                ctxt.orbits[iv],
                vslope=avs[iv],
                vitcp=1e0,
                oslope=aos[iv],
                oitcp=aoi[iv],
            )
            allimout.extend(imout)
            pass
        out = tldlc(
            np.abs(ctxt.allz),
            r,
            g1=float(ctxt.g1[0]),
            g2=float(ctxt.g2[0]),
            g3=float(ctxt.g3[0]),
            g4=float(ctxt.g4[0]),
        )
        out = out * np.array(allimout)
        out = out[ctxt.valid]
        pass
    if 'JWST' in ctxt.observatory:
        imnodes = specparams[-ctxt.nodeshape[-1] :]
        lcnodes = specparams[: -ctxt.nodeshape[-1]]
        out = tldlc(
            abs(ctxt.allz),
            float(lcnodes[0]),
            g1=ctxt.lclds[0],
            g2=ctxt.lclds[1],
            g3=ctxt.lclds[2],
            g4=ctxt.lclds[3],
            g5=ctxt.lclds[4],
            g6=ctxt.lclds[5],
            g7=ctxt.lclds[6],
            g8=ctxt.lclds[7],
        ) * orbitalim(ctxt.time, imnodes)
        pass
    return out


# ----------------------------------- --------------------------------
# -- BINNING FUNCTION -- ---------------------------------------------
def binnagem(t, nbins):
    '''
    R. ESTRELA: Binning the wavelength template
    '''
    tmax = t[0][-1]
    tmin = t[0][0]
    tbin = (tmax - tmin) * np.arange(nbins + 1) / nbins
    tbin = tbin + tmin
    lower = np.resize(tbin, len(tbin) - 1)
    tmid = lower + 0.5 * np.diff(tbin)
    return tmid, lower


# ---------------------- ---------------------------------------------
# !!! GMR HUH? NOT ALLOWED !!!
# -- FAST SPECTRUM -- ------------------------------------------------
# def fastspec(
#    fin, nrm, wht, ext, selftype, chainlen=int(1e4), p=None, verbose=False
# ):


##########################################################
# phasecurve, eclipse, and transit fitting algorithm with
# nearest neighbor detrending
class pc_fitter:
    '''pc_fitter'''

    def __init__(
        self,
        time,
        data,
        dataerr,
        prior,
        bounds,
        syspars,
        neighbors=100,
        mode='ns',
        verbose=False,
    ):
        self.time = time
        self.data = data
        self.dataerr = dataerr
        self.prior = copy.deepcopy(prior)
        self.bounds = bounds
        self.syspars = syspars
        self.neighbors = neighbors
        self.verbose = verbose
        # content is defined later but placeholder for pylint
        self.phase = None
        self.transit = None
        self.wf = None
        self.model = None
        self.detrended = None
        self.detrendederr = None
        self.residuals = None
        self.chi2 = None
        self.bic = None

        if mode == 'ns':
            self.fit_nested()
        else:
            self.fit_lm()

    def fit_lm(self):
        '''fit_lm ds'''
        freekeys = list(self.bounds.keys())
        boundarray = np.array([self.bounds[k] for k in freekeys])

        # trim data around predicted transit/eclipse time
        self.gw, self.nearest = elca.gaussian_weights(
            self.syspars, neighbors=self.neighbors
        )

        def lc2min(pars):
            for i, p in enumerate(pars):
                self.prior[freekeys[i]] = p
            lightcurve = elca.phasecurve(self.time, self.prior)
            detrended = self.data / lightcurve
            wf = elca.weightedflux(detrended, self.gw, self.nearest)
            model = lightcurve * wf
            return ((self.data - model) / self.dataerr) ** 2

        res = least_squares(
            lc2min,
            x0=[self.prior[k] for k in freekeys],
            bounds=[boundarray[:, 0], boundarray[:, 1]],
            jac='3-point',
            loss='linear',
            method='dogbox',
            xtol=None,
            ftol=1e-5,
            tr_options='exact',
            verbose=True,
        )

        self.parameters = copy.deepcopy(self.prior)
        self.errors = {}

        for i, k in enumerate(freekeys):
            self.parameters[k] = res.x[i]
            self.errors[k] = 0

        self.create_fit_variables()

    def fit_nested(self):
        '''fit_nested ds'''
        freekeys = list(self.bounds.keys())
        boundarray = np.array([self.bounds[k] for k in freekeys])
        bounddiff = np.diff(boundarray, 1).reshape(-1)

        # trim data around predicted transit/eclipse time
        self.gw, self.nearest = elca.gaussian_weights(
            self.syspars, neighbors=self.neighbors
        )

        def lc2min_transit(pars):
            '''lc2min_transit ds'''
            for i, p in enumerate(pars):
                self.prior[freekeys[i]] = p
            lightcurve = elca.transit(self.time, self.prior)
            detrended = self.data / lightcurve
            wf = elca.weightedflux(detrended, self.gw, self.nearest)
            model = lightcurve * wf
            return -np.sum(((self.data - model) / self.dataerr) ** 2)

        def lc2min_phasecurve(pars):
            '''lc2min_phasecurve ds'''
            for i, p in enumerate(pars):
                self.prior[freekeys[i]] = p
            lightcurve = elca.phasecurve(self.time, self.prior)
            detrended = self.data / lightcurve
            wf = elca.weightedflux(detrended, self.gw, self.nearest)
            model = lightcurve * wf
            return -np.sum(((self.data - model) / self.dataerr) ** 2)

        def prior_transform_basic(upars):
            '''prior_transform_basic ds'''
            return boundarray[:, 0] + bounddiff * upars

        def prior_transform_phasecurve(upars):
            '''prior_transform_phasecurve ds'''
            vals = boundarray[:, 0] + bounddiff * upars

            # set limits of phase amplitude to be less than eclipse depth or user bound
            edepth = (
                vals[freekeys.index('rprs')] ** 2 * vals[freekeys.index('fpfs')]
            )
            for k in ['c1', 'c2']:
                if k in freekeys:
                    # conditional prior needed to conserve energy
                    if k == 'c1':
                        ki = freekeys.index(k)
                        vals[ki] = upars[ki] * 0.4 * edepth + 0.1 * edepth
                    if k == 'c2':
                        ki = freekeys.index(k)
                        vals[ki] = upars[ki] * 0.25 * edepth - 0.125 * edepth
            return vals

        if self.verbose:
            if 'fpfs' in freekeys:
                self.results = ReactiveNestedSampler(
                    freekeys, lc2min_phasecurve, prior_transform_phasecurve
                ).run(max_ncalls=2e5)
            else:
                self.results = ReactiveNestedSampler(
                    freekeys, lc2min_transit, prior_transform_basic
                ).run(max_ncalls=2e5)
        else:
            if 'fpfs' in freekeys:
                self.results = ReactiveNestedSampler(
                    freekeys, lc2min_phasecurve, prior_transform_phasecurve
                ).run(
                    max_ncalls=2e5,
                    show_status=self.verbose,
                    viz_callback=self.verbose,
                )
            else:
                self.results = ReactiveNestedSampler(
                    freekeys, lc2min_transit, prior_transform_basic
                ).run(
                    max_ncalls=2e5,
                    show_status=self.verbose,
                    viz_callback=self.verbose,
                )

        self.errors = {}
        self.quantiles = {}
        self.parameters = copy.deepcopy(self.prior)

        for i, key in enumerate(freekeys):

            self.parameters[key] = self.results['maximum_likelihood']['point'][
                i
            ]
            self.errors[key] = self.results['posterior']['stdev'][i]
            self.quantiles[key] = [
                self.results['posterior']['errlo'][i],
                self.results['posterior']['errup'][i],
            ]

        # self.results['maximum_likelihood']
        self.create_fit_variables()

    def create_fit_variables(self):
        '''create_fit_variables ds'''
        self.phase = (self.time - self.parameters['tmid']) / self.parameters[
            'per'
        ]
        self.transit = elca.phasecurve(self.time, self.parameters)
        detrended = self.data / self.transit
        self.wf = elca.weightedflux(detrended, self.gw, self.nearest)
        self.model = self.transit * self.wf
        self.detrended = self.data / self.wf
        self.detrendederr = self.dataerr
        self.residuals = self.data - self.model
        self.chi2 = np.sum(self.residuals**2 / self.dataerr**2)
        self.bic = len(self.bounds) * np.log(len(self.time)) - 2 * np.log(
            self.chi2
        )

    def plot_bestfit(self, bin_dt=10.0 / (60 * 24), zoom=False, phase=True):
        '''plot_bestfit ds'''
        f = plt.figure(figsize=(12, 7))
        # f.subplots_adjust(top=0.94,bottom=0.08,left=0.07,right=0.96)
        ax_lc = plt.subplot2grid((4, 5), (0, 0), colspan=5, rowspan=3)
        ax_res = plt.subplot2grid((4, 5), (3, 0), colspan=5, rowspan=1)
        axs = [ax_lc, ax_res]

        bt, bf, _ = elca.time_bin(self.time, self.detrended, bin_dt)
        bp = (bt - self.parameters['tmid']) / self.parameters['per']

        if phase:
            axs[0].plot(bp, bf, 'co', alpha=0.5, zorder=2)
            axs[0].plot(self.phase, self.transit, 'r-', zorder=3)
            axs[0].set_xlim([min(self.phase), max(self.phase)])
            axs[0].set_xlabel("Phase ")
        else:
            axs[0].plot(bt, bf, 'co', alpha=0.5, zorder=2)
            axs[0].plot(self.time, self.transit, 'r-', zorder=3)
            axs[0].set_xlim([min(self.time), max(self.time)])
            axs[0].set_xlabel("Time [day]")

        axs[0].set_ylabel("Relative Flux")
        axs[0].grid(True, ls='--')

        if zoom:
            axs[0].set_ylim(
                [
                    1 - 1.25 * self.parameters['rprs'] ** 2,
                    1 + 0.5 * self.parameters['rprs'] ** 2,
                ]
            )
        else:
            if phase:
                axs[0].errorbar(
                    self.phase,
                    self.detrended,
                    yerr=np.std(self.residuals) / np.median(self.data),
                    ls='none',
                    marker='.',
                    color='black',
                    zorder=1,
                    alpha=0.025,
                )
            else:
                axs[0].errorbar(
                    self.time,
                    self.detrended,
                    yerr=np.std(self.residuals) / np.median(self.data),
                    ls='none',
                    marker='.',
                    color='black',
                    zorder=1,
                    alpha=0.025,
                )

        bt, br, _ = elca.time_bin(
            self.time, self.residuals / np.median(self.data) * 1e6, bin_dt
        )
        bp = (bt - self.parameters['tmid']) / self.parameters['per']

        if phase:
            axs[1].plot(
                self.phase,
                self.residuals / np.median(self.data) * 1e6,
                'k.',
                alpha=0.15,
                label=fr'$\sigma$ = {np.std(self.residuals / np.median(self.data) * 1e6):.0f} ppm',
            )
            axs[1].plot(
                bp,
                br,
                'c.',
                alpha=0.5,
                zorder=2,
                label=fr'$\sigma$ = {np.std(br):.0f} ppm',
            )
            axs[1].set_xlim([min(self.phase), max(self.phase)])
            axs[1].set_xlabel("Phase")
        else:
            axs[1].plot(
                self.time,
                self.residuals / np.median(self.data) * 1e6,
                'k.',
                alpha=0.15,
                label=fr'$\sigma$ = {np.std(self.residuals / np.median(self.data) * 1e6):.0f} ppm',
            )
            axs[1].plot(
                bt,
                br,
                'c.',
                alpha=0.5,
                zorder=2,
                label=fr'$\sigma$ = {np.std(br):.0f} ppm',
            )
            axs[1].set_xlim([min(self.time), max(self.time)])
            axs[1].set_xlabel("Time [day]")

        axs[1].legend(loc='best')
        axs[1].set_ylabel("Residuals [ppm]")
        axs[1].grid(True, ls='--')
        plt.tight_layout()
        return f, axs

    def plot_posterior(self):
        '''plot_posterior ds'''
        ranges = []
        mask1 = np.ones(
            len(self.results['weighted_samples']['logl']), dtype=bool
        )
        mask2 = np.ones(
            len(self.results['weighted_samples']['logl']), dtype=bool
        )
        mask3 = np.ones(
            len(self.results['weighted_samples']['logl']), dtype=bool
        )
        titles = []
        labels = []
        flabels = {
            'rprs': r'R$_{p}$/R$_{s}$',
            'tmid': r'T$_{mid}$',
            'ars': r'a/R$_{s}$',
            'inc': r'I',
            'u1': r'u$_1$',
            'fpfs': r'F$_{p}$/F$_{s}$',
            'omega': r'$\omega$',
            'ecc': r'$e$',
            'c0': r'$c_0$',
            'c1': r'$c_1$',
            'c2': r'$c_2$',
            'c3': r'$c_3$',
            'c4': r'$c_4$',
            'a0': r'$a_0$',
            'a1': r'$a_1$',
            'a2': r'$a_2$',
        }
        # constrain plots to +/- 4 sigma and estimate sigma levels
        for i, key in enumerate(self.quantiles):
            titles.append(
                f"{self.parameters[key]:.5f} +- {self.errors[key]:.5f}"
            )

            if key == 'fpfs':
                ranges.append(
                    [
                        self.parameters[key] - 3 * self.errors[key],
                        self.parameters[key] + 3 * self.errors[key],
                    ]
                )
            else:
                ranges.append(
                    [
                        self.parameters[key] - 4 * self.errors[key],
                        self.parameters[key] + 4 * self.errors[key],
                    ]
                )

            mask3 = (
                mask3
                & (
                    self.results['weighted_samples']['points'][:, i]
                    > (self.parameters[key] - 3 * self.errors[key])
                )
                & (
                    self.results['weighted_samples']['points'][:, i]
                    < (self.parameters[key] + 3 * self.errors[key])
                )
            )

            mask1 = (
                mask1
                & (
                    self.results['weighted_samples']['points'][:, i]
                    > (self.parameters[key] - self.errors[key])
                )
                & (
                    self.results['weighted_samples']['points'][:, i]
                    < (self.parameters[key] + self.errors[key])
                )
            )

            mask2 = (
                mask2
                & (
                    self.results['weighted_samples']['points'][:, i]
                    > (self.parameters[key] - 2 * self.errors[key])
                )
                & (
                    self.results['weighted_samples']['points'][:, i]
                    < (self.parameters[key] + 2 * self.errors[key])
                )
            )

            labels.append(flabels.get(key, key))

        chi2 = self.results['weighted_samples']['logl'] * -2
        fig = elca.corner(
            self.results['weighted_samples']['points'],
            labels=labels,
            bins=int(np.sqrt(self.results['samples'].shape[0])),
            plot_range=ranges,
            plot_contours=True,
            levels=[chi2[mask1].max(), chi2[mask2].max(), chi2[mask3].max()],
            titles=titles,
            data_kwargs={
                'c': chi2,
                'vmin': np.percentile(chi2[mask3], 1),
                'vmax': np.percentile(chi2[mask3], 99),
                'cmap': 'viridis',
            },
            label_kwargs={
                'labelpad': 15,
            },
            hist_kwargs={
                'color': 'black',
            },
        )
        return fig, None

    def plot_btempcurve(self, bandpass='IRAC 3.6um'):
        '''plot_btempcurve ds'''
        fig = plt.figure(figsize=(13, 7))
        ax_lc = plt.subplot2grid((4, 5), (0, 0), colspan=5, rowspan=3)
        ax_res = plt.subplot2grid((4, 5), (3, 0), colspan=5, rowspan=1)
        axs = [ax_lc, ax_res]

        phase = (self.time - self.parameters['tmid']) / self.parameters['per']
        bin_dt = 10.0 / 24.0 / 60.0
        bt, bf, _ = elca.time_bin(self.time, self.detrended, bin_dt)
        bp = (bt - self.parameters['tmid']) / self.parameters['per']
        bt, br, _ = elca.time_bin(self.time, self.residuals, bin_dt)

        bcurve = elca.brightness(bt, self.parameters)
        ogfpfs = self.parameters['fpfs']
        tbcurve = np.ones(bcurve.shape)
        for i, bc in enumerate(bcurve):
            self.parameters['fpfs'] = max(
                (bc - 1) / self.parameters['rprs'] ** 2, 0.00001
            )
            tbcurve[i] = brightnessTemp(self.parameters, bandpass)
        self.parameters['fpfs'] = ogfpfs

        # residuals
        axs[1].plot(
            phase,
            self.residuals / np.median(self.data) * 1e6,
            'k.',
            alpha=0.15,
            label=fr'$\sigma$ = {np.std(self.residuals / np.median(self.data) * 1e6):.0f} ppm',
        )

        axs[1].plot(
            bp,
            1e6 * br / np.median(self.data),
            'w.',
            zorder=2,
            label=fr'$\sigma$ = {np.std(1e6 * br / np.median(self.data)):.0f} ppm',
        )

        axs[1].set_xlim([min(phase), max(phase)])
        axs[1].set_xlabel("Phase")
        axs[1].legend(loc='best')
        axs[1].set_ylabel("Residuals [ppm]")
        axs[1].grid(True, ls='--')

        axs[0].errorbar(
            phase,
            self.detrended,
            yerr=np.std(self.residuals) / np.median(self.data),
            ls='none',
            marker='.',
            color='black',
            alpha=0.1,
            zorder=1,
        )

        # map color to equilibrium temperature
        im = axs[0].scatter(
            bp,
            bf,
            marker='o',
            c=tbcurve,
            vmin=500,
            vmax=2750,
            cmap='jet',
            zorder=2,
            s=20,
        )
        cbar = plt.colorbar(im)
        cbar.ax.set_xlabel("B. Temp. [K]")

        axs[0].plot(phase, self.transit, 'w--', zorder=3)
        axs[0].set_xlim([min(phase), max(phase)])
        axs[0].set_xlabel("Phase ")

        axs[0].set_ylabel("Relative Flux")
        axs[0].grid(True, ls='--')
        axs[0].set_ylim([0.955, 1.03])

        plt.tight_layout()
        return fig, axs

    def plot_pixelmap(self, title='', savedir=None):
        '''plot_pixelmap ds'''
        fig, ax = plt.subplots(1, figsize=(8.5, 7))
        xcent = self.syspars[:, 0]  # weighted flux x-cntroid
        ycent = self.syspars[:, 1]  # weighted flux y-centroid
        npp = self.syspars[:, 2]  # noise pixel parameter
        normpp = (npp - npp.min()) / (npp.max() - npp.min())  # norm btwn 0-1
        normpp *= 20
        normpp += 20
        im = ax.scatter(
            xcent,
            ycent,
            c=self.wf / np.median(self.wf),
            marker='.',
            vmin=0.99,
            vmax=1.01,
            alpha=0.5,
            cmap='jet',
            s=normpp,
        )
        ax.set_xlim(
            [
                np.median(xcent) - 3 * np.std(xcent),
                np.median(xcent) + 3 * np.std(xcent),
            ]
        )
        ax.set_ylim(
            [
                np.median(ycent) - 3 * np.std(ycent),
                np.median(ycent) + 3 * np.std(ycent),
            ]
        )

        ax.set_title(title, fontsize=14)
        ax.set_xlabel('X-Centroid [px]', fontsize=14)
        ax.set_ylabel('Y-Centroid [px]', fontsize=14)
        cbar = fig.colorbar(im)
        cbar.set_label(
            'Relative Pixel Response', fontsize=14, rotation=270, labelpad=15
        )

        plt.tight_layout()
        if savedir:
            plt.savefig(savedir + title + ".png")
            plt.close()
        return fig, ax

    pass


def brightnessTemp(priors, f='IRAC 3.6um'):
    '''Solve for Tb using Fp/Fs, Ts and a filter bandpass'''
    if '3.6' in f or '36' in f:
        waveset = np.linspace(3.15, 3.9, 1000) * astropy.units.micron
    else:
        waveset = np.linspace(4, 5, 1000) * astropy.units.micron

    def f2min(T, *args):
        fpfs, tstar, waveset = args
        fstar = BlackBody(waveset, tstar * astropy.units.K)
        fplanet = BlackBody(waveset, T * astropy.units.K)
        fp = np.trapz(fplanet, waveset)
        fs = np.trapz(fstar, waveset)
        return (fp / fs) - fpfs

    tb = brentq(f2min, 1, 3500, args=(priors['fpfs'], priors['T*'], waveset))
    return tb


# --------------------------------------------------------------------
# -- NORMALIZATION -- ------------------------------------------------
def norm_jwst_niriss(cal, tme, fin, out, selftype, _debug=False):
    '''
    K. PEARSON:
        normalize each ramp
        remove nans, remove zeros, 3 sigma clip time series
    '''
    normed = False
    priors = fin['priors'].copy()

    planetloop = [
        pnet
        for pnet in tme['data'].keys()
        if (pnet in priors.keys()) and tme['data'][pnet][selftype]
    ]

    for p in planetloop:
        out['data'][p] = {}

        keys = ['TIME', 'SPEC', 'WAVE', 'RAMP_NUM']
        for k in keys:
            out['data'][p][k] = np.array(cal['data'][k])

        # time order things
        ordt = np.argsort(out['data'][p]['TIME'])
        for k in out['data'][p].keys():
            out['data'][p][k] = out['data'][p][k][ordt]

        # 3 sigma clip flux time series
        if selftype == 'transit':
            phase = (out['data'][p]['TIME'] - fin['priors'][p]['t0']) / fin[
                'priors'
            ][p]['period']
        elif selftype == 'eclipse':
            priors = fin['priors']
            w = priors[p].get('omega', 0)
            tme = priors[p]['t0'] + priors[p]['period'] * 0.5 * (
                1 + priors[p]['ecc'] * (4.0 / np.pi) * np.cos(np.deg2rad(w))
            )
            phase = (out['data'][p]['TIME'] - tme) / fin['priors'][p]['period']
        else:
            log.warning(
                'TRANSIT norm_jwst_niriss: UNKNOWN DATA TYPE (%s)', selftype
            )
            phase = []

        badmask = np.zeros(out['data'][p]['TIME'].shape).astype(bool)
        for i in np.unique(tme['data'][p][selftype]):
            for r in np.unique(out['data'][p]['RAMP_NUM']):
                # mask out orbit + RAMP
                omask = np.round(phase) == i
                rmask = out['data'][p]['RAMP_NUM'] == r

                dt = (
                    np.nanmean(np.diff(out['data'][p]['TIME'][omask])) * 24 * 60
                )
                ndt = int(5 / dt) * 2 + 1  # number of exposures in 10 minutes
                wlc = sigma_clip(
                    out['data'][p]['SPEC'].sum(1)[omask & rmask], ndt
                )
                badmask[omask & rmask] = badmask[omask & rmask] | np.isnan(wlc)

        # remove outliers
        for k in out['data'][p].keys():
            out['data'][p][k] = out['data'][p][k][~badmask]

        # pass information along
        out['data'][p]['transit'] = tme['data'][p]['transit']
        out['data'][p]['eclipse'] = tme['data'][p]['eclipse']
        out['data'][p]['phasecurve'] = tme['data'][p]['phasecurve']

        if out['data'][p][selftype]:
            normed = True
            out['STATUS'].append(True)

    return normed


def norm_spitzer(cal, tme, fin, out, selftype):
    '''
    K. PEARSON: aperture selection, remove nans, remove zeros, 3 sigma clip time series
    '''
    normed = False
    priors = fin['priors'].copy()

    planetloop = [
        pnet
        for pnet in tme['data'].keys()
        if (pnet in priors.keys()) and tme['data'][pnet][selftype]
    ]

    for p in planetloop:
        out['data'][p] = {}

        # make sure cal/tme are in sync
        # mask = ~np.array(cal['data']['FAILED'])

        keys = [
            'TIME',
            'WX',
            'WY',
            'FRAME',
        ]
        for k in keys:
            out['data'][p][k] = np.array(cal['data'][k])

        # is set later during aperture selection
        out['data'][p]['PHOT'] = np.zeros(len(cal['data']['TIME']))
        out['data'][p]['NOISEPIXEL'] = np.zeros(len(cal['data']['TIME']))

        # remove nans
        nanmask = np.isnan(out['data'][p]['PHOT'])
        for k in out['data'][p].keys():
            nanmask = nanmask | np.isnan(out['data'][p][k])

        for k in out['data'][p].keys():
            out['data'][p][k] = out['data'][p][k][~nanmask]

        # time order things
        ordt = np.argsort(out['data'][p]['TIME'])
        for k in out['data'][p].keys():
            out['data'][p][k] = out['data'][p][k][ordt]
        cflux = np.array(cal['data']['PHOT'])[~nanmask][ordt]
        cnpp = np.array(cal['data']['NOISEPIXEL'])[~nanmask][ordt]

        # 3 sigma clip flux time series
        phase = (out['data'][p]['TIME'] - fin['priors'][p]['t0']) / fin[
            'priors'
        ][p]['period']
        badmask = np.zeros(out['data'][p]['TIME'].shape).astype(bool)

        # estimate transit duration
        smaors = fin['priors'][p]['sma'] / fin['priors']['R*'] / ssc['Rsun/AU']
        tdur = fin['priors'][p]['period'] / (np.pi) / smaors
        pdur = 1.75 * tdur / fin['priors'][p]['period']

        # loop over orbital epochs
        for i in np.unique(tme['data'][p][selftype]):

            # mask out orbit
            omask = (phase > (i - pdur)) & (phase < (i + pdur))
            dt = np.nanmean(np.diff(out['data'][p]['TIME'][omask])) * 24 * 60
            if np.isnan(dt):
                continue
            if dt == 0:
                continue

            ndt = int(7 / dt) * 2 + 1
            ndt = max(51, ndt)

            # aperture selection
            stds = []
            for j in range(cflux.shape[1]):
                stds.append(np.nanstd(sigma_clip(cflux[omask, j], ndt)))

            bi = np.argmin(stds)
            out['data'][p]['PHOT'][omask] = cflux[omask, bi]
            out['data'][p]['NOISEPIXEL'][omask] = cnpp[omask, bi]

            # sigma clip and remove nans
            photmask = np.isnan(sigma_clip(out['data'][p]['PHOT'][omask], ndt))
            xmask = np.isnan(sigma_clip(out['data'][p]['WX'][omask], ndt))
            ymask = np.isnan(sigma_clip(out['data'][p]['WY'][omask], ndt))
            nmask = np.isnan(
                sigma_clip(out['data'][p]['NOISEPIXEL'][omask], ndt)
            )
            zmask = out['data'][p]['PHOT'][omask] == 0

            badmask[omask] = photmask | xmask | ymask | nmask | zmask

        # remove outliers
        for k in out['data'][p].keys():
            out['data'][p][k] = out['data'][p][k][~badmask]

        # pass information along
        out['data'][p]['transit'] = tme['data'][p]['transit']
        out['data'][p]['eclipse'] = tme['data'][p]['eclipse']
        out['data'][p]['phasecurve'] = tme['data'][p]['phasecurve']
        if out['data'][p][selftype]:
            normed = True
            out['STATUS'].append(True)

    return normed


def sigma_clip(ogdata, dt):
    '''sigma_clip ds'''
    mdata = savgol_filter(ogdata, dt, 2)
    res = ogdata - mdata
    try:
        std = np.nanmedian(
            [np.nanstd(np.random.choice(res, 100)) for i in range(250)]
        )
    except IndexError:
        std = np.nanstd(res)  # biased by outliers
    mask = np.abs(res) > 3 * std
    data = copy.deepcopy(ogdata)
    data[mask] = np.nan
    return data


def eclipse_ratio(priors, p='b', f='IRAC 3.6um', verbose=True):
    '''eclipse_ratio ds'''
    Te = priors['T*'] * (1 - 0.1) ** 0.25 * np.sqrt(0.5 / priors[p]['ars'])

    rprs = (
        priors[p]['rp']
        * astropy.constants.R_jup
        / (priors['R*'] * astropy.constants.R_sun)
    )
    tdepth = rprs.value**2

    # bandpass integrated flux for planet
    wave36 = np.linspace(3.15, 3.95, 1000) * astropy.units.micron
    wave45 = np.linspace(4, 5, 1000) * astropy.units.micron

    try:
        fplanet = BlackBody(Te * astropy.units.K)(wave36)
        fstar = BlackBody(priors['T*'] * astropy.units.K)(wave36)
    except TypeError:
        fplanet = BlackBody(wave36, Te * astropy.units.K)
        fstar = BlackBody(wave36, priors['T*'] * astropy.units.K)

    fp36 = np.trapz(fplanet, wave36)
    fs36 = np.trapz(fstar, wave36)

    try:
        fplanet = BlackBody(Te * astropy.units.K)(wave45)
        fstar = BlackBody(priors['T*'] * astropy.units.K)(wave45)
    except TypeError:
        fplanet = BlackBody(wave45, Te * astropy.units.K)
        fstar = BlackBody(wave45, priors['T*'] * astropy.units.K)

    fp45 = np.trapz(fplanet, wave45)
    fs45 = np.trapz(fstar, wave45)

    if verbose:
        print(f" Stellar temp: {priors['T*']:.1f} K")
        print(f" Transit Depth: {tdepth * 100:.4f} %")
        pass

    if '3.6' in f or '36' in f:
        if verbose:
            print(
                f" Eclipse Depth @ IRAC 1 (3.6um): ~{tdepth * fp36 / fs36 * 1e6:.0f} ppm"
            )
            print(f"         Fp/Fs @ IRAC 1 (3.6um): ~{fp36 / fs36:.4f}")
        return float(fp36 / fs36)
    if verbose:
        print(
            f" Eclipse Depth @ IRAC 2 (4.5um): ~{tdepth * fp45 / fs45 * 1e6:.0f} ppm"
        )
        print(f"         Fp/Fs @ IRAC 2 (4.5um): ~{fp45 / fs45:.4f}")
    return float(fp45 / fs45)


def lightcurve_jwst_niriss(
    nrm, fin, out, selftype, _fltr, hstwhitelight_sv, method='ns'
):
    '''
    K. PEARSON: white light curve fit for orbital solution
    '''

    wl = False
    priors = fin['priors'].copy()
    planetloop = list(nrm['data'].keys())

    for p in planetloop:
        out['data'][p] = []

        # extract data based on phase
        if selftype == 'transit':
            phase = (nrm['data'][p]['TIME'] - fin['priors'][p]['t0']) / fin[
                'priors'
            ][p]['period']
        elif selftype == 'eclipse':
            priors = fin['priors']
            w = priors[p].get('omega', 0)
            tme = priors[p]['t0'] + priors[p]['period'] * 0.5 * (
                1 + priors[p]['ecc'] * (4.0 / np.pi) * np.cos(np.deg2rad(w))
            )
            phase = (nrm['data'][p]['TIME'] - tme) / fin['priors'][p]['period']
        else:
            log.warning(
                'TRANSIT lightcurve_jwst_niriss: UNKNOWN DATA TYPE (%s)',
                selftype,
            )
            phase = []

        # loop through epochs
        ec = 0  # event counter
        for event in nrm['data'][p][selftype]:
            # compute phase + priors
            smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
            # smaors_up = (priors[p]['sma']+3*priors[p]['sma_uperr'])/(priors['R*']-abs(priors['R*_lowerr']))/ssc['Rsun/AU']
            # smaors_lo = (priors[p]['sma']-abs(3*priors[p]['sma_lowerr']))/(priors['R*']+priors['R*_uperr'])/ssc['Rsun/AU']

            # GMR: F841 local variable '_tmid' is assigned to but never used
            # _tmid = priors[p]['t0'] + event * priors[p]['period']

            # to do: update duration for eccentric orbits
            # https://arxiv.org/pdf/1001.2010.pdf eq 16
            tdur = priors[p]['period'] / (np.pi) / smaors
            rprs = (priors[p]['rp'] * 7.1492e7) / (priors['R*'] * 6.955e8)
            # inc_lim = 90 - np.rad2deg(np.arctan((priors[p]['rp'] * ssc['Rjup/Rsun'] + priors['R*']) / (priors[p]['sma']/ssc['Rsun/AU'])))
            w = priors[p].get('omega', 0)

            # mask out data by event type
            pmask = (phase > event - 1.5 * tdur / priors[p]['period']) & (
                phase < event + 1.5 * tdur / priors[p]['period']
            )

            # extract data + collapse into whitelight
            subt = nrm['data'][p]['TIME'][pmask]
            rnum = nrm['data'][p]['RAMP_NUM'][pmask]

            # future filter out noise channels?
            aper = nrm['data'][p]['SPEC'][pmask].sum(1)
            aper_err = np.sqrt(aper)

            # normalize each ramp by OoT baseline
            # for r in np.unique(rnum):
            #    rmask = rnum==r
            # ootmask = (phase[pmask] < event-.5*tdur/priors[p]['period']) | (phase[pmask] > event+.5*tdur/priors[p]['period'])
            #    aper_err[rmask] /= np.median(aper[ootmask&rmask])
            #    aper[rmask] /= np.median(aper[ootmask&rmask])
            #    # future improve with quadratic detrend?

            # take max ramp
            rmask = rnum == np.max(rnum)
            aper = aper[rmask]
            aper_err = aper_err[rmask]
            subt = subt[rmask]

            # diagnostic
            # plt.scatter(subt,aper,c=rnum,marker='.'); plt.colorbar(); plt.show()

            # can't solve for wavelengths greater than below
            # whiteld = createldgrid([2.5],[2.6], priors, segmentation=int(10), verbose=verbose)
            # whiteld = createldgrid([wmin],[wmax], priors, segmentation=int(1), verbose=verbose)

            # LDTK breaks for Spitzer https://github.com/hpparvi/ldtk/issues/11
            # filters = [BoxcarFilter('a', 3150, 3950)]
            # tstar = priors['T*']
            # terr = np.sqrt(abs(priors['T*_uperr']*priors['T*_lowerr']))
            # fehstar = priors['FEH*']
            # feherr = np.sqrt(abs(priors['FEH*_uperr']*priors['FEH*_lowerr']))
            # loggstar = priors['LOGG*']
            # loggerr = np.sqrt(abs(priors['LOGG*_uperr']*priors['LOGG*_lowerr']))
            # sc = LDPSetCreator(teff=(tstar, terr), logg=(loggstar, loggerr), z=(fehstar, feherr), filters=filters)
            # ps = sc.create_profiles(nsamples=int(1e4))
            # cq,eq = ps.coeffs_qd(do_mc=True)

            tpars = {
                'rprs': rprs,
                'tmid': priors[p]['t0'] + event * priors[p]['period'],
                'inc': priors[p]['inc'],
                'ars': smaors,
                'per': priors[p]['period'],
                'ecc': priors[p]['ecc'],
                'omega': priors[p].get('omega', 0),
                # non-linear limb darkening TODO
                'u0': 0,
                'u1': 0,
                'u2': 0,
                'u3': 0,
                # quadratic detrending model
                # a0 + a1*t + a2*t^2
                'a0': np.median(aper),
                'a1': 0,
                'a2': 0,
            }

            try:
                tpars['inc'] = hstwhitelight_sv['data'][p]['mcpost']['mean'][
                    'inc'
                ]
            except KeyError:
                tpars['inc'] = priors[p]['inc']

            # future impose smaller constraint on tmid ?

            # define free parameters
            if selftype == 'transit':
                mybounds = {
                    'rprs': [0, 1.25 * tpars['rprs']],
                    'tmid': [
                        tpars['tmid'] - 10.0 / (24 * 60),
                        tpars['tmid'] + 10.0 / (24 * 60),
                    ],
                    'ars': [tpars['ars_lowerr'], tpars['ars_uperr']],
                    'a0': [min(aper), max(aper)],
                }
            elif selftype == 'eclipse':
                mybounds = {
                    'rprs': [0, 0.5 * tpars['rprs']],
                    'tmid': [min(subt), max(subt)],
                    'ars': [tpars['ars_lowerr'], tpars['ars_uperr']],
                    'a0': [min(aper), max(aper)],
                }
            else:
                log.warning(
                    'TRANSIT lightcurve_jwst_niriss: UNKNOWN DATA TYPE (%s)',
                    selftype,
                )
                mybounds = {}

            # switch later
            myfit = pc_fitter(
                subt, aper, aper_err, tpars, mybounds, [], mode=method
            )

            # write fit to state vector
            terrs = {}
            for k in myfit.bounds.keys():
                tpars[k] = myfit.parameters[k]
                terrs[k] = myfit.errors[k]

            out['data'][p].append({})
            out['data'][p][ec]['time'] = subt
            out['data'][p][ec]['flux'] = aper
            out['data'][p][ec]['err'] = aper_err
            out['data'][p][ec]['ramp_num'] = rnum
            out['data'][p][ec]['model'] = myfit.model
            out['data'][p][ec]['transit'] = myfit.transit
            out['data'][p][ec]['residuals'] = myfit.residuals
            out['data'][p][ec]['detrended'] = myfit.detrended

            out['data'][p][ec]['pars'] = copy.deepcopy(tpars)
            out['data'][p][ec]['errs'] = copy.deepcopy(terrs)

            # state vectors for classifer
            z, _phase = tm.time2z(
                subt,
                tpars['inc'],
                tpars['tmid'],
                tpars['ars'],
                tpars['per'],
                tpars['ecc'],
            )
            out['data'][p][ec]['postsep'] = z
            out['data'][p][ec]['allwhite'] = myfit.detrended
            out['data'][p][ec]['postlc'] = myfit.transit
            out['STATUS'].append(True)
            wl = True
            ec += 1
    return wl


def jwst_niriss_spectrum(nrm, fin, out, selftype, wht, method='lm'):
    '''
    K. PEARSON: multi-wavelength transit fitting - priors from whitelight
    '''
    spec = False
    priors = fin['priors'].copy()
    planetloop = list(nrm['data'].keys())

    for p in planetloop:
        out['data'][p] = []

        # extract data based on phase
        if selftype == 'transit':
            phase = (nrm['data'][p]['TIME'] - fin['priors'][p]['t0']) / fin[
                'priors'
            ][p]['period']
        elif selftype == 'eclipse':
            priors = fin['priors']
            w = priors[p].get('omega', 0)
            tme = priors[p]['t0'] + priors[p]['period'] * 0.5 * (
                1 + priors[p]['ecc'] * (4.0 / np.pi) * np.cos(np.deg2rad(w))
            )
            phase = (nrm['data'][p]['TIME'] - tme) / fin['priors'][p]['period']
        else:
            log.warning(
                'TRANSIT jwst_niriss_spectrum: UNKNOWN DATA TYPE (%s)', selftype
            )
            phase = []

        # loop through epochs
        ec = 0  # event counter
        for event in nrm['data'][p][selftype]:

            # compute phase + priors
            smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
            # smaors_up = (priors[p]['sma']+3*priors[p]['sma_uperr'])/(priors['R*']-abs(priors['R*_lowerr']))/ssc['Rsun/AU']
            # smaors_lo = (priors[p]['sma']-abs(3*priors[p]['sma_lowerr']))/(priors['R*']+priors['R*_uperr'])/ssc['Rsun/AU']

            # tmid = priors[p]['t0'] + event*priors[p]['period']

            # to do: update duration for eccentric orbits
            # https://arxiv.org/pdf/1001.2010.pdf eq 16
            tdur = priors[p]['period'] / (np.pi) / smaors
            rprs = (priors[p]['rp'] * 7.1492e7) / (priors['R*'] * 6.955e8)
            # inc_lim = 90 - np.rad2deg(np.arctan((priors[p]['rp'] * ssc['Rjup/Rsun'] + priors['R*']) / (priors[p]['sma']/ssc['Rsun/AU'])))
            w = priors[p].get('omega', 0)

            # mask out data by event type
            pmask = (phase > event - 1.5 * tdur / priors[p]['period']) & (
                phase < event + 1.5 * tdur / priors[p]['period']
            )

            # extract data based on phase
            subt = nrm['data'][p]['TIME'][pmask]
            rnum = nrm['data'][p]['RAMP_NUM'][pmask]

            # alloc data to save each wavelength to
            out['data'][p].append({})
            out['data'][p][ec]['wave'] = []
            out['data'][p][ec]['rprs'] = []
            out['data'][p][ec]['rprs_err'] = []
            out['data'][p][ec]['time'] = []
            out['data'][p][ec]['flux'] = []
            out['data'][p][ec]['detrended'] = []
            out['data'][p][ec]['transit'] = []
            out['data'][p][ec]['flux_err'] = []
            out['data'][p][ec]['std'] = []
            out['data'][p][ec]['residuals'] = []

            # for each wavelength bin
            bs = 16  # binsize
            for wl in range(
                5, nrm['data'][p]['SPEC'][pmask].shape[1] - 5 - bs, bs
            ):

                aper = nrm['data'][p]['SPEC'][pmask][:, wl : wl + bs].sum(1)
                aper_err = np.sqrt(aper)

                # wave solution is assumed to be the same for all images
                wmin = min(
                    nrm['data'][p]['WAVE'][0][wl],
                    nrm['data'][p]['WAVE'][0][wl + bs],
                )
                wmax = max(
                    nrm['data'][p]['WAVE'][0][wl],
                    nrm['data'][p]['WAVE'][0][wl + bs],
                )

                # normalize each ramp by OoT baseline
                # for r in np.unique(rnum):
                #    rmask = rnum==r
                #    ootmask = (phase[pmask] < event-.55*tdur/priors[p]['period']) | (phase[pmask] > event+.55*tdur/priors[p]['period'])
                # future fit for normalization offsets
                # aper_err[rmask] /= np.median(aper[ootmask&rmask])
                # aper[rmask] /= np.median(aper[ootmask&rmask])
                # future
                # sigma clip individual time series
                # diagnostic
                # plt.scatter(subt,aper,c=rnum,marker='.'); plt.colorbar(); plt.show()

                # can't solve for wavelengths greater than below
                # whiteld = createldgrid([2.5],[2.6], priors, segmentation=int(10), verbose=verbose)
                # whiteld = createldgrid([wmin],[wmax], priors, segmentation=int(1), verbose=verbose)

                # LDTK breaks for Spitzer https://github.com/hpparvi/ldtk/issues/11
                # filters = [BoxcarFilter('a', 3150, 3950)]
                # tstar = priors['T*']
                # terr = np.sqrt(abs(priors['T*_uperr']*priors['T*_lowerr']))
                # fehstar = priors['FEH*']
                # feherr = np.sqrt(abs(priors['FEH*_uperr']*priors['FEH*_lowerr']))
                # loggstar = priors['LOGG*']
                # loggerr = np.sqrt(abs(priors['LOGG*_uperr']*priors['LOGG*_lowerr']))
                # sc = LDPSetCreator(teff=(tstar, terr), logg=(loggstar, loggerr), z=(fehstar, feherr), filters=filters)
                # ps = sc.create_profiles(nsamples=int(1e4))
                # cq,eq = ps.coeffs_qd(do_mc=True)

                # use last ramp
                rmask = rnum == np.max(rnum)
                aper = aper[rmask]
                aper_err = aper_err[rmask]
                subtt = subt[rmask]

                tpars = {
                    'rprs': wht['data'][p][ec]['pars']['rprs'],
                    'tmid': wht['data'][p][ec]['pars']['tmid'],
                    'inc': wht['data'][p][ec]['pars']['inc'],
                    'ars': wht['data'][p][ec]['pars']['ars'],
                    'per': priors[p]['period'],
                    'ecc': priors[p]['ecc'],
                    'omega': priors[p].get('omega', 0),
                    # non-linear limb darkening
                    'u0': 0,
                    'u1': 0,
                    'u2': 0,
                    'u3': 0,
                    # quadratic detrending model
                    # a0 + a1*t + a2*t^2
                    'a0': np.median(aper),
                    'a1': 0,
                    'a2': 0,
                }

                # define free parameters
                if selftype == 'transit':
                    mybounds = {
                        'rprs': [
                            # fluxuate by +/- 2000 ppm
                            (rprs**2 - 1000 / 1e6) ** 0.5,
                            (rprs**2 + 1000 / 1e6) ** 0.5,
                        ],
                        'a0': [min(aper), max(aper)],
                    }
                elif selftype == 'eclipse':
                    mybounds = {
                        'rprs': [
                            (rprs**2 - 500 / 1e6) ** 0.5,
                            (rprs**2 + 500 / 1e6) ** 0.5,
                        ],
                        'a0': [min(aper), max(aper)],
                    }
                else:
                    log.warning(
                        'TRANSIT jwst_niriss_spectrum: UNKNOWN DATA TYPE (%s)',
                        selftype,
                    )
                    mybounds = {}

                myfit = pc_fitter(
                    subtt, aper, aper_err, tpars, mybounds, [], mode=method
                )

                # write to SV
                out['data'][p][ec]['wave'].append(0.5 * (wmin + wmax))
                out['data'][p][ec]['rprs'].append(myfit.parameters['rprs'])
                out['data'][p][ec]['rprs_err'].append(myfit.errors['rprs'])
                out['data'][p][ec]['time'].append(myfit.time)
                out['data'][p][ec]['flux'].append(myfit.data)
                out['data'][p][ec]['detrended'].append(myfit.detrended)
                out['data'][p][ec]['transit'].append(myfit.transit)
                out['data'][p][ec]['flux_err'].append(myfit.dataerr)
                out['data'][p][ec]['std'].append(np.std(myfit.residuals))
                out['data'][p][ec]['residuals'].append(myfit.residuals)

                # state vectors for classifer
                z, _phase = tm.time2z(
                    subt,
                    tpars['inc'],
                    tpars['tmid'],
                    tpars['ars'],
                    tpars['per'],
                    tpars['ecc'],
                )
                out['data'][p][ec]['postsep'] = z
                out['data'][p][ec]['allwhite'] = myfit.detrended
                out['data'][p][ec]['postlc'] = myfit.transit

            # copy format to match HST
            out['data'][p][ec]['ES'] = np.copy(out['data'][p][ec]['rprs'])
            out['data'][p][ec]['ESerr'] = np.copy(
                out['data'][p][ec]['rprs_err']
            )
            out['data'][p][ec]['WB'] = np.copy(out['data'][p][ec]['wave'])

            out['STATUS'].append(True)
            spec = True
            ec += 1

    return spec


def lightcurve_spitzer(nrm, fin, out, selftype, fltr, hstwhitelight_sv):
    '''
    K. PEARSON: modeling of transits and eclipses from Spitzer
    '''
    wl = False
    priors = fin['priors'].copy()
    planetloop = list(nrm['data'].keys())

    for p in planetloop:

        out['data'][p] = []

        # extract data based on phase
        if selftype == 'transit':
            phase = (nrm['data'][p]['TIME'] - fin['priors'][p]['t0']) / fin[
                'priors'
            ][p]['period']
        elif selftype == 'eclipse':
            priors = fin['priors']
            w = priors[p].get('omega', 0)
            tme = priors[p]['t0'] + priors[p]['period'] * 0.5 * (
                1 + priors[p]['ecc'] * (4.0 / np.pi) * np.cos(np.deg2rad(w))
            )
            phase = (nrm['data'][p]['TIME'] - tme) / fin['priors'][p]['period']

        # loop through epochs
        ec = 0  # event counter
        for event in nrm['data'][p][selftype]:
            try:
                # compute phase + priors
                smaors = priors[p]['sma'] / priors['R*'] / ssc['Rsun/AU']
                # smaors_up = (priors[p]['sma']+priors[p]['sma_uperr'])/(priors['R*']-abs(priors['R*_lowerr']))/ssc['Rsun/AU']
                # smaors_lo = (priors[p]['sma']-abs(priors[p]['sma_lowerr']))/(priors['R*']+priors['R*_uperr'])/ssc['Rsun/AU']

                # to do: update duration for eccentric orbits
                # https://arxiv.org/pdf/1001.2010.pdf eq 16
                tdur = priors[p]['period'] / (np.pi) / smaors
                rprs = (priors[p]['rp'] * 7.1492e7) / (priors['R*'] * 6.955e8)
                # inc_lim = 90 - np.rad2deg(np.arctan((priors[p]['rp'] * ssc['Rjup/Rsun'] + priors['R*']) / (priors[p]['sma']/ssc['Rsun/AU'])))
                w = priors[p].get('omega', 0)
                tmid = priors[p]['period'] * event + priors[p]['t0']

                # mask out data by event type
                if selftype == 'transit':
                    pmask = (
                        phase > event - 1.5 * tdur / priors[p]['period']
                    ) & (phase < event + 1.5 * tdur / priors[p]['period'])
                elif selftype == 'eclipse':
                    pmask = (
                        phase > event - 2.5 * tdur / priors[p]['period']
                    ) & (phase < event + 2.5 * tdur / priors[p]['period'])
                else:
                    log.warning(
                        'TRANSIT lightcurve_spitzer: UNKNOWN DATA TYPE (%s)',
                        selftype,
                    )
                    pmask = False

                # extract aperture photometry data
                subt = nrm['data'][p]['TIME'][pmask]
                aper = nrm['data'][p]['PHOT'][pmask]
                aper_err = np.sqrt(aper)

                priors[p]['ars'] = smaors
                # fpfs = eclipse_ratio(priors, p, fltr)

                # search priors for limb darkening
                if '36' in fltr:
                    pkey = 'Spitzer_IRAC1_subarray'
                elif '45' in fltr:
                    pkey = 'Spitzer_IRAC2_subarray'
                else:
                    log.warning(
                        'TRANSIT lightcurve_spitzer: UNKNOWN IRAC FILTER (%s)',
                        fltr,
                    )
                    pkey = None

                if pkey in priors[p].keys():
                    u0 = priors[p][pkey][0]
                    u1 = priors[p][pkey][1]
                    u2 = priors[p][pkey][2]
                    u3 = priors[p][pkey][3]
                else:
                    u0 = 0
                    u1 = 0
                    u2 = 0
                    u3 = 0

                tpars = {
                    # Star
                    'T*': priors['T*'],
                    # transit
                    'rprs': rprs,
                    'ars': smaors,
                    'tmid': tmid,
                    'per': priors[p]['period'],
                    'inc': priors[p]['inc'],
                    'omega': priors['b'].get('omega', 0),
                    'ecc': priors['b']['ecc'],
                    # limb darkening (nonlinear - exotethys - pylightcurve)
                    # precompute and add to priors in target.edit
                    'u0': u0,
                    'u1': u1,
                    'u2': u2,
                    'u3': u3,
                    # phase curve amplitudes
                    'c0': 0,
                    'c1': 0,
                    'c2': 0,
                    'c3': 0,
                    'c4': 0,
                    # 'fpfs': fpfs,
                }

                try:
                    tpars['inc'] = hstwhitelight_sv['data'][p]['mcpost'][
                        'mean'
                    ]['inc']
                except KeyError:
                    tpars['inc'] = priors[p]['inc']

                # remove first 30 min of data after any big gaps, ramp
                tmask = np.ones(subt.shape).astype(bool)

                smask = np.argsort(subt)
                dts = np.diff(subt[smask])
                dmask = dts > (2.0 / (24 * 60))

                if np.isnan(dts.mean()):
                    continue
                if dts.mean() == 0:
                    continue

                ndt = int(15.0 / (24 * 60 * dts.mean())) * 2 + 1
                ndt = max(25, ndt)

                tmask[0 : int(2 * ndt)] = False  # mask first 30 minutes of data

                # feature engineer a ramp correction
                ramp = np.exp(
                    -np.arange(len(tmask))
                    * dts.mean()
                    / ((subt.max() - subt.min()) / 20)
                )
                # reset ramp after big gap
                for idx in np.argwhere(dmask).flatten():
                    ramp[idx - 1 :] = np.exp(
                        -np.arange(len(ramp[idx - 1 :])) * dts.mean()
                    )

                # gather detrending parameters
                wxa = nrm['data'][p]['WX'][pmask]
                wya = nrm['data'][p]['WY'][pmask]
                npp = nrm['data'][p]['NOISEPIXEL'][pmask]

                # remove zeros and nans
                zmask = (
                    (aper != 0)
                    & (aper_err != 0)
                    & (~np.isnan(aper))
                    & (~np.isnan(aper_err))
                )
                if zmask.sum() < 10:
                    continue

                aper = aper[zmask]
                aper_err = aper_err[zmask]
                subt = subt[zmask]
                wxa = wxa[zmask]
                wya = wya[zmask]
                npp = npp[zmask]
                ramp = ramp[zmask]

                syspars = np.array([wxa, wya, npp, ramp]).T

                # 10 minute time scale
                nneighbors = int(10.0 / 24.0 / 60.0 / np.mean(np.diff(subt)))
                nneighbors = min(200, nneighbors)

                # define free parameters
                if selftype == 'transit':
                    mybounds = {
                        'rprs': [0, 1.5 * tpars['rprs']],
                        'tmid': [tmid - 0.01, tmid + 0.01],
                        # 'ars':[smaors_lo,smaors_up]
                        'inc': [tpars['inc'] - 3, min(90, tpars['inc'] + 3)],
                    }
                    myfit = elca.lc_fitter(
                        subt,
                        aper,
                        aper_err,
                        syspars,
                        tpars,
                        mybounds,
                        neighbors=nneighbors,
                        max_ncalls=2e5,
                        verbose=False,
                    )
                elif selftype == 'eclipse':

                    # perform another round of sigma clipping
                    photmask = ~np.isnan(sigma_clip(aper, nneighbors))
                    wxmask = ~np.isnan(sigma_clip(wxa, nneighbors))
                    wymask = ~np.isnan(sigma_clip(wya, nneighbors))
                    nppmask = ~np.isnan(sigma_clip(npp, nneighbors))
                    totalmask = photmask & wxmask & wymask & nppmask

                    aper = aper[totalmask]
                    aper_err = aper_err[totalmask]
                    subt = subt[totalmask]
                    syspars = syspars[totalmask]

                    mybounds = {
                        'rprs': [0, 0.5 * tpars['rprs']],
                        'tmid': [tme - 0.01, tme + 0.01],
                        'inc': [tpars['inc'] - 3, min(90, tpars['inc'] + 3)],
                        # 'ars':[smaors_lo,smaors_up],
                    }

                    # zero out limb darkening
                    tpars['u0'] = 0
                    tpars['u1'] = 0
                    tpars['u2'] = 0
                    tpars['u3'] = 0

                    # modify to get proper duration
                    tpars['omega'] = priors['b'].get('omega', 0) + 180

                    # fit the eclipse
                    myfit = elca.lc_fitter(
                        subt,
                        aper,
                        aper_err,
                        syspars,
                        tpars,
                        mybounds,
                        neighbors=nneighbors,
                        max_ncalls=2e5,
                        verbose=False,
                    )
                else:
                    log.warning(
                        'TRANSIT lightcurve_spitzer: UNKNOWN DATA TYPE (%s)',
                        selftype,
                    )
                    myfit = None  # this will crash. hopefully never gets here

                # copy best fit parameters and uncertainties
                for k in myfit.bounds.keys():
                    print(
                        f" {k} = {myfit.parameters[k]:.6f} +/- {myfit.errors[k]:.6f}"
                    )

                out['data'][p].append({})
                out['data'][p][ec]['time'] = subt
                out['data'][p][ec]['flux'] = aper
                out['data'][p][ec]['err'] = aper_err
                out['data'][p][ec]['xcent'] = wxa
                out['data'][p][ec]['ycent'] = wya
                out['data'][p][ec]['npp'] = npp
                out['data'][p][ec]['wf'] = myfit.wf
                out['data'][p][ec]['model'] = myfit.model
                out['data'][p][ec]['transit'] = myfit.transit
                out['data'][p][ec]['residuals'] = myfit.residuals
                out['data'][p][ec]['detrended'] = myfit.detrended
                out['data'][p][ec]['filter'] = fltr
                out['data'][p][ec]['final_pars'] = copy.deepcopy(
                    myfit.parameters
                )
                out['data'][p][ec]['final_errs'] = copy.deepcopy(myfit.errors)

                out['data'][p][ec]['plot_bestfit'] = save_plot_myfit(
                    myfit.plot_bestfit
                )
                out['data'][p][ec]['plot_posterior'] = save_plot_myfit(
                    myfit.plot_posterior
                )
                out['data'][p][ec]['plot_pixelmap'] = save_plot_myfit(
                    myfit.plot_pixelmap
                )

                # convert transit duration to seconds
                tdur = myfit.duration_measured * 24 * 60 * 60
                tdur_freq = 1 / tdur

                out['data'][p][ec]['plot_residual_fft'] = plot_residual_fft(
                    selftype,
                    fltr,
                    p,
                    aper,
                    subt,
                    myfit,
                    tdur_freq=tdur_freq,
                )

                z, _phase = tm.time2z(
                    subt,
                    tpars['inc'],
                    tpars['tmid'],
                    tpars['ars'],
                    tpars['per'],
                    tpars['ecc'],
                )
                out['data'][p][ec]['postsep'] = z
                out['data'][p][ec]['allwhite'] = myfit.detrended
                out['data'][p][ec]['postlc'] = myfit.transit

                ec += 1
                out['STATUS'].append(True)
                wl = True
            except NameError as e:
                print("Error:", e)
                out['data'][p].append({})
                out['data'][p][ec].append({'error': e})

            pass
        pass
    return wl


def spitzer_spectrum(wht, out, ext):
    '''
    K. PEARSON put data in same format as HST spectrum
    '''

    update = False
    for p in wht['data'].keys():
        out['data'][p] = {}
        out['data'][p]['WB'] = []
        out['data'][p]['ES'] = []
        out['data'][p]['ESerr'] = []

        for i in range(len(wht['data'][p])):
            if '36' in ext:
                out['data'][p]['WB'].append(3.6)
            elif '45' in ext:
                out['data'][p]['WB'].append(4.5)
            elif '58' in ext:
                out['data'][p]['WB'].append(5.8)
            elif '80' in ext:
                out['data'][p]['WB'].append(8.0)
            else:
                continue

            out['data'][p]['ES'].append(
                wht['data'][p][i]['final_pars']['rprs']
            )  # rp/rs
            out['data'][p]['ESerr'].append(
                wht['data'][p][i]['final_errs']['rprs']
            )  # upper bound

            update = True
    return update


def jwst_lightcurve(sv, savedir=None, suptitle=''):
    '''jwst_lightcurve ds'''
    f = plt.figure(figsize=(12, 7))
    # f.subplots_adjust(top=0.94,bottom=0.08,left=0.07,right=0.96)
    ax_lc = plt.subplot2grid((4, 5), (0, 0), colspan=5, rowspan=3)
    ax_res = plt.subplot2grid((4, 5), (3, 0), colspan=5, rowspan=1)
    axs = [ax_lc, ax_res]

    bt, bf, _ = elca.time_bin(sv['time'], sv['detrended'])

    axs[0].errorbar(
        sv['time'],
        sv['detrended'],
        yerr=np.std(sv['residuals']) / np.median(sv['flux']),
        ls='none',
        marker='.',
        color='black',
        zorder=1,
        alpha=0.5,
    )
    axs[0].plot(bt, bf, 'c.', alpha=0.5, zorder=2)
    axs[0].plot(sv['time'], sv['transit'], 'r-', zorder=3)
    axs[0].set_xlabel("Time [day]")
    axs[0].set_ylabel("Relative Flux")
    axs[0].grid(True, ls='--')

    axs[1].plot(
        sv['time'],
        sv['residuals'] / np.median(sv['flux']) * 1e6,
        'k.',
        alpha=0.5,
    )
    bt, br, _ = elca.time_bin(
        sv['time'], sv['residuals'] / np.median(sv['flux']) * 1e6
    )
    axs[1].plot(bt, br, 'c.', alpha=0.5, zorder=2)
    axs[1].set_xlabel("Time [day]")
    axs[1].set_ylabel("Residuals [ppm]")
    axs[1].grid(True, ls='--')
    plt.tight_layout()

    if savedir:
        plt.savefig(savedir + suptitle + ".png")
        plt.close()
    return f


def composite_spectrum(SV, target, p='b'):
    '''
    K. PEARSON combine the filters into one plot
    '''
    myfig, ax = plt.subplots(figsize=(15, 7))
    colors = ['pink', 'red', 'green', 'cyan', 'blue', 'purple']
    ci = 0
    # keys need to be the same as active filters
    for name in SV.keys():
        if name in ('data', 'STATUS'):
            continue
        SV1 = SV[name]
        if SV1['data'].keys():
            fname = name.split('-')[1] + ' ' + name.split('-')[3]
            vspectrum = np.array(SV1['data'][p]['ES'])
            specwave = np.array(SV1['data'][p]['WB'])
            specerr = np.array(SV1['data'][p]['ESerr'])
            specerr = abs(vspectrum**2 - (vspectrum + specerr) ** 2)
            vspectrum = vspectrum**2
            ax.errorbar(
                specwave,
                1e2 * vspectrum,
                fmt='.',
                yerr=1e2 * specerr,
                alpha=0.2,
                color=colors[ci],
            )
            if 'Spitzer' in name:
                if specwave.shape[0] > 0:
                    waveb = np.mean(specwave)
                    specb = np.nansum(vspectrum / (specerr**2)) / np.nansum(
                        1.0 / (specerr**2)
                    )
                    errb = np.nanmedian((specerr)) / np.sqrt(specwave.shape[0])
                    ax.errorbar(
                        waveb,
                        1e2 * specb,
                        fmt='^',
                        yerr=1e2 * errb,
                        color=colors[ci],
                        label=fname,
                    )
            else:
                # Smooth spectrum
                waveb, specb, errb = bin_spectrum(specwave, vspectrum, specerr)

                ax.errorbar(
                    waveb,
                    1e2 * specb,
                    fmt='^',
                    yerr=1e2 * errb,
                    color=colors[ci],
                    label=fname,
                )

        try:
            add_scale_height_labels(SV1['data'][p], vspectrum, ax, myfig)
        except (KeyError, ValueError):
            # print("couldn't plot scale height")
            pass

        ci += 1

    ax.set_title(target + " " + p, fontsize=14)
    ax.set_xlabel(str('Wavelength [$\\mu m$]'), fontsize=14)
    ax.set_ylabel(str('$(R_p/R_*)^2$ [%]'), fontsize=14)
    ax.set_xscale('log')
    ax.legend(
        loc='best', shadow=False, frameon=False, fontsize='20', scatterpoints=1
    )
    return myfig


def hstspectrum(out, fltrs):
    '''MERGE SPECTRUM STIS AND WFC3 AND PLACE AT THE END OF THE SPECTRUM LIST'''
    exospec = False
    #     allnames = [SV.__name for SV in spec_list] #all names of the filters
    #     allnames = np.array(allnames)
    allstatus = [SV['STATUS'][-1] for SV in out]  # list of True or False
    allstatus = np.array(allstatus)
    allwav = []
    allwav_lw = []
    allwav_up = []
    allspec = []
    allspec_err = []
    allfltrs = []
    checkwav = []
    for ids, status in enumerate(allstatus[:-1]):
        valid = 'STIS' in fltrs[ids]
        valid = valid or 'WFC3' in fltrs[ids]
        if status and valid:
            for planet in out[ids]['data'].keys():
                wav = out[ids]['data'][planet]['WB']
                allwav.extend(out[ids]['data'][planet]['WB'])
                allwav_lw.extend(out[ids]['data'][planet]['WBlow'])
                allwav_up.extend(out[ids]['data'][planet]['WBup'])
                allspec.extend(out[ids]['data'][planet]['ES'])
                allspec_err.extend(out[ids]['data'][planet]['ESerr'])
                # for i in range(0,len(wav)):
                for w in wav:
                    allfltrs.append(fltrs[ids])
                    checkwav.append(w)
                    pass
                # order everything using allwav before saving them
                out[-1]['data'][planet] = {
                    'WB': np.sort(np.array(allwav)),
                    'WBlow': [x for _, x in sorted(zip(allwav, allwav_lw))],
                    'WBup': [x for _, x in sorted(zip(allwav, allwav_up))],
                    'ES': [x for _, x in sorted(zip(allwav, allspec))],
                    'ESerr': [x for _, x in sorted(zip(allwav, allspec_err))],
                    'Fltrs': [x for _, x in sorted(zip(allwav, allfltrs))],
                    'Hs': out[ids]['data'][planet]['Hs'],
                }
            exospec = True  # return if all inputs were empty
            out[-1]['STATUS'].append(True)
    return exospec


def bin_spectrum(specwave, vspectrum, specerr, binsize=4):

    nspec = int(specwave.size / binsize)
    minspec = np.nanmin(specwave)
    maxspec = np.nanmax(specwave)
    scale = (maxspec - minspec) / (1e0 * nspec)
    wavebin = scale * np.arange(nspec) + minspec
    deltabin = np.diff(wavebin)[0]
    cbin = wavebin + deltabin / 2e0

    specbin = []
    errbin = []
    for eachbin in cbin:
        select = specwave < (eachbin + deltabin / 2e0)
        select = select & (specwave >= (eachbin - deltabin / 2e0))
        select = select & np.isfinite(vspectrum)
        if np.sum(np.isfinite(vspectrum[select])) > 0:
            specbin.append(
                np.nansum(vspectrum[select] / (specerr[select] ** 2))
                / np.nansum(1.0 / (specerr[select] ** 2))
            )
            errbin.append(
                np.nanmedian((specerr[select])) / np.sqrt(np.sum(select))
            )
            pass
        else:
            specbin.append(np.nan)
            errbin.append(np.nan)
            pass
        pass

    waveb = np.array(cbin)
    specb = np.array(specbin)
    errb = np.array(errbin)
    return waveb, specb, errb
