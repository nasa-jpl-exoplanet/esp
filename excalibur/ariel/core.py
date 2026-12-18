'''ariel core ds'''

# Heritage code shame:
# pylint: disable=invalid-name
# pylint: disable=too-many-branches,too-many-locals,too-many-nested-blocks,too-many-statements,too-many-arguments,too-many-positional-arguments,too-many-function-args

# -- IMPORTS -- ------------------------------------------------------
import logging

# import excalibur
import excalibur.system.core as syscore
import excalibur.util.cerberus as crbutil

from excalibur.ariel.metallicity import (
    massMetalRelation,
    massMetalRelationDisp,
    randomCtoO_linear,
)
from excalibur.ariel.clouds import fixedCloudParameters, randomCloudParameters
from excalibur.ariel.ariel_instrument_model import (
    load_ariel_instrument,
    load_arielrad_results,
    calculate_ariel_instrument,
)
from excalibur.ariel.forward_models import make_cerberus_atmos
from excalibur.cerberus.core import myxsecs
from excalibur.cerberus.forward_model import TPprofile
from excalibur.cerberus.teagrid import get_TEA_grid
from excalibur.ariel.plotters import (
    plot_spectrum,
    plot_spectrum_topmolecules,
    plot_depthprobed,
    plot_vertical_profiles,
)

# import os
# import sys

# import pickle
import numpy as np
import scipy.constants as cst

log = logging.getLogger(__name__)


# ----------------- --------------------------------------------------
# -- SIMULATE ARIEL SPECTRA ------------------------------------------
def calc_mmw_Hs(pressureArray, temperature, logg, X2Hr=0, useTEA=False):
    '''
    calculate the mean molecular weight and scale height
    '''

    if useTEA:
        # log.error('TEA removed for now')
        # tempCoeffs = [0, temperature, 0, 1, 0, -1, 1, 0, -1, 1]  # isothermal
        mixratioprofiles = crbutil.calcTEA(
            np.array([temperature] * len(pressureArray)),
            # tempCoeffs,
            pressureArray,
            metallicity=10.0**X2Hr,
        )
        # have to take the average! (same as done in crbce)
        mixratio = {}
        for molecule in mixratioprofiles:
            mixratio[molecule] = np.log10(
                np.mean(10.0 ** mixratioprofiles[molecule])
            )

        mmw, fH2, fHe = crbutil.getmmw(mixratio)

        # (uncomment to compare TEC vs TEA)
        # print('TEA:', mixratio, fH2, fHe)
        # print('TEA: water profile', mixratioprofiles['H2O'])
        # mixratio, mixratioprofiles, fH2, fHe = crbutil.crbce(
        #    pressureArray, temperature, X2Hr=X2Hr
        # )
        # print('TEC:', mixratio, fH2, fHe)
        # print('TEC: water profile', mixratioprofiles['H2O'])

    else:
        # mixratio, mixratioprofiles, fH2, fHe = crbutil.crbce(
        mixratio, _, fH2, fHe = crbutil.crbce(
            pressureArray, temperature, X2Hr=X2Hr
        )
        mmw, fH2, fHe = crbutil.getmmw(
            mixratio,
            protosolar=False,
            fH2=fH2,
            fHe=fHe,
        )
    # print('mmw      (inside)', mmw, fH2, fHe)

    # print('mixratio (inside)', mixratio, fH2, fHe)
    # X2Hr=cheq['XtoH'])
    # assume solar C/O,N/O,S/O for now
    # C2Or=cheq['CtoO'], N2Or=cheq['NtoO'])

    mmw_kg = mmw * cst.m_p  # [kg]
    Hs = (
        cst.Boltzmann * temperature / mmw_kg / 1e-2 / (10.0 ** float(logg))
    )  # [m]

    return mmw, mixratio, Hs


def simulate_spectra(
    target,
    system_dict,
    ancil_dict,
    runtime,
    out,
    debug=False,
    verbose=False,
):
    '''
    Simulate Ariel spectra, adding noise based on the Ariel instrument model
    Mulitple spectra are now calculated, allowing a choice within cerberus.atmos fitting
    1) only Cerberus atmosphere models now; Taurex option removed Dec.2024
    2) with or without clouds
    3) two models for metallicity/mmw (mmw=2.3 or FINESSE mass-metallicity relation)
    4) TEC vs TEA (DISEQ is not implemented yet)
    '''

    testTarget = bool(target.startswith('test'))

    # select Tier-1 or Tier-2 for spectra SNR
    tier = runtime['ariel_simspectrum_tier'].value()

    sscmks = syscore.ssconstants(mks=True)

    system_params = system_dict['priors']
    ancil_params = ancil_dict['data']

    # maybe save/read the xslib file from disk.
    # for debugging at least, since it's a lot faster that way
    # xslibSaveDir = os.path.join(excalibur.context['data_dir'], 'bryden/')

    # specify which models should be calculated (use these as keys within data)
    atmosModels = [
        # 'cerberus',
        # 'cerberusNonisothermal',
        # 'cerberusTEA',
        # 'cerberusTEANonisothermal',
        'cerberusTEAgrid',
        # 'cerberusTEAgridNonisothermal',
        # 'cerberusNoclouds',
        # 'cerberusNocloudsNonisothermal',
        # 'cerberusTEANoclouds',
        # 'cerberusTEAgridNoclouds',
        # 'cerberuslowmmw',
        # 'cerberuslowmmwNoclouds',
        # 'cerberusGemliNoclouds',
        # 'cerberusWaterNoclouds',
        'cerberusTEAgridHIRES',
    ]

    if testTarget:
        atmosModels = [
            'cerberus',
            'cerberusTEA',
            'cerberusNoclouds',
            'cerberusTEANoclouds',
        ]

    # load TEA equilibrium chemistry interpolation grid
    modelName = (
        'Pgrid_'
        + str(runtime['cerberus_crbmodel_nlevels'].value())
        + 'levels'
        + str(runtime['cerberus_crbmodel_Hsmax'].value())
        + 'scaleHeights'
    )
    interp_tea = get_TEA_grid(modelName, debug=debug)

    solarCtoO = 0.54951

    out['data']['models'] = atmosModels
    # save target,planet names, for plotting (in states.py)
    out['data']['target'] = target
    out['data']['planets'] = system_params['planets']

    # save the cross-section library from one model to the next (no need to re-calculate)
    # but be careful, it has to be defined for each planet letter
    xslib = {'data': {}, 'STATUS': [False]}

    completed_at_least_one_planet = False
    for planet_letter in system_params['planets']:
        out['data'][planet_letter] = {}

        # set the random seed as a function of target name
        #  (otherwise all spectra have identical noise realizations!)
        #  (also they would have the same C/O and metallicity offset!)
        intFromTarget = 1  # arbitrary initialization for the random seed
        # for the test targets, use a new set of noise for each target
        if testTarget:
            intFromTarget += int(target[-3:])
        for char in target + ' ' + planet_letter:
            intFromTarget = (
                runtime['ariel_simspectrum_randomseed'].value() * intFromTarget
                + ord(char)
            ) % 1000000
        np.random.seed(intFromTarget)

        # load in the wavelength bins and the noise model
        # there is a separate SNR file for each planet
        targetplanet = target + ' ' + planet_letter
        if testTarget:
            # use HD 209458 SNR as a default for test cases
            targetplanet = 'HD 209458 b'

        # select old ArielRad format (results read from a large table) or
        # newer ArielRad format (separate file for each target) or
        # run current ArielRad (results calculated internally)
        oldArielRadformat = False
        newArielRadformat = True
        if oldArielRadformat:
            ariel_instrument = load_ariel_instrument(
                targetplanet,
                runtime,
            )
        elif newArielRadformat:
            ariel_instrument = load_arielrad_results(
                targetplanet,
                runtime,
            )

            # old_ariel_instrument = load_ariel_instrument(
            #    targetplanet,
            #    runtime,
            # )
            # print('old Nvisits',old_ariel_instrument['nVisits'])
            # print('new Nvisits',ariel_instrument['nVisits'])
            # print('old median noise',np.median(old_ariel_instrument['noise']))
            # print('new median noise',np.median(ariel_instrument['noise']))
        else:
            ariel_instrument = calculate_ariel_instrument(
                targetplanet,
                system_params,
                ancil_params,
                runtime,
                verbose=verbose,
            )
        if ariel_instrument:
            # asdf : LATER : add in uncertainty scatter to these model parameters
            model_params = {
                'T*': system_params['T*'],
                'R*': system_params['R*'],
                'Rp': system_params[planet_letter]['rp'],
                'Mp': system_params[planet_letter]['mass'],
                'logg': system_params[planet_letter]['logg'],
                'sma': system_params[planet_letter]['sma'],
                'Teq': system_params[planet_letter]['teq'],
            }

            # Calculate the atmosphere scale height
            #  cerberus wants it, to normalize the spectrum
            #  (some of this code is copied from transit/core)
            #  NOTE : sma is system, but should be model value.  EDIT LATER?
            eqtemp = model_params['T*'] * np.sqrt(
                model_params['R*']
                * sscmks['Rsun/AU']
                / (2.0 * model_params['sma'])
            )
            pgrid = np.exp(
                np.arange(
                    np.log(runtime['cerberus_crbmodel_solrad'].value())
                    - runtime['cerberus_crbmodel_Hsmax'].value(),
                    np.log(runtime['cerberus_crbmodel_solrad'].value())
                    + runtime['cerberus_crbmodel_Hsmax'].value()
                    / runtime['cerberus_crbmodel_nlevels'].value(),
                    runtime['cerberus_crbmodel_Hsmax'].value()
                    / (runtime['cerberus_crbmodel_nlevels'].value() - 1),
                )
            )
            pressure = pgrid[::-1]

            # planet metallicity is from an assumed mass-metallicity relation
            #  with scatter included
            # planet metallicity should be defined relative to the stellar metallicity
            metallicity_star_dex = system_params['FEH*']
            M_p = model_params['Mp']
            if runtime['ariel_simspectrum_includeMetallicityDispersion']:
                # make sure that the random mass is fixed for each target planet
                np.random.seed(intFromTarget + 1234)
                metallicity_planet_dex = massMetalRelationDisp(
                    metallicity_star_dex,
                    M_p,
                    thorngren=runtime['ariel_simspectrum_thorngrenMassMetals'],
                    chachan=runtime['ariel_simspectrum_chachanMassMetals'],
                    dispersion=runtime[
                        'ariel_simspectrum_metallicityDispersion'
                    ].value(),
                )
            else:
                metallicity_planet_dex = massMetalRelation(
                    metallicity_star_dex,
                    M_p,
                    thorngren=runtime['ariel_simspectrum_thorngrenMassMetals'],
                    chachan=runtime['ariel_simspectrum_chachanMassMetals'],
                )
            # print('metallicity_star_dex',metallicity_star_dex)
            # print('metallicity_planet_dex',metallicity_planet_dex)
            # metallicity_planet_dex_nonrandom = massMetalRelation(metallicity_star_dex, M_p,
            #          thorngren=runtime['ariel_simspectrum_thorngrenMassMetals'])
            #          chachan=runtime['ariel_simspectrum_chachanMassMetals'])
            # print('metallicity_planet_dex (non random)',metallicity_planet_dex_nonrandom)
            # print('planet mass',M_p)

            # make sure that the random C/O is fixed for each target planet
            np.random.seed(intFromTarget + 12345)
            # this is linear C/O, not dex

            # option to use da Silva 2024 C/O trend as the baseline,
            #  (before adding on some dispersion)
            if runtime['ariel_simspectrum_CtoOdaSilva']:
                CtoOstar = ancil_params['CO*']
                CtoO_planet_linear = randomCtoO_linear(
                    logCtoOaverage=CtoOstar + np.log10(solarCtoO),
                    logCtoOdispersion=runtime[
                        'ariel_simspectrum_CtoOdispersion'
                    ].value(),
                )
                # oldCtoO_planet_linear = randomCtoO_linear(
                #    logCtoOaverage=runtime['ariel_simspectrum_CtoOaverage'].value(),
                #    logCtoOdispersion=runtime['ariel_simspectrum_CtoOdispersion'].value(),
                # )
                # print('CtoO_planet_linear new,old',
                #      CtoO_planet_linear,oldCtoO_planet_linear)
            else:
                CtoO_planet_linear = randomCtoO_linear(
                    logCtoOaverage=runtime[
                        'ariel_simspectrum_CtoOaverage'
                    ].value(),
                    logCtoOdispersion=runtime[
                        'ariel_simspectrum_CtoOdispersion'
                    ].value(),
                )
                # print('CtoO_planet_linear',CtoO_planet_linear)

            # Load the instrument model and rescale based on #-of-transits
            uncertainties = ariel_instrument['noise']
            # use #-of-visits our ArielRad calculation, not from Edwards table
            visits = ariel_instrument['nVisits']
            if verbose:
                print('# of visits:', visits, '   tier:', tier)

            uncertainties /= np.sqrt(float(visits))

            # allow for arbitrary scaling of the spectrum SNR during testing
            if verbose:
                print(
                    'SNR adjustment factor:',
                    runtime['ariel_simspectrum_SNRadjustment'].value(),
                )
            if runtime['ariel_simspectrum_SNRadjustment']:
                uncertainties /= runtime[
                    'ariel_simspectrum_SNRadjustment'
                ].value()

            # ________LOOP OVER ALL SELECTED MODELS_______
            opticalDepthProfiles = {}
            for atmosModel in atmosModels:
                if verbose:
                    print()
                    print('starting Atmospheric Model:', atmosModel)
                useTEA = bool('TEA' in atmosModel)
                useTEAgrid = bool('TEAgrid' in atmosModel)
                if useTEA:
                    chemistry = 'TEA'
                else:
                    chemistry = 'TEC'
                if useTEAgrid:
                    teagrid = interp_tea
                else:
                    teagrid = None
                # consider non-isothermal T-P profiles
                isothermal = not bool('Nonisothermal' in atmosModel)
                if isothermal:
                    model_params['Tparams'] = None
                    model_params['temperatures'] = np.array(
                        [model_params['Teq']] * len(pressure)
                    )
                else:
                    model_params['Tparams'] = eqtemp * np.array(
                        [
                            1.4,
                            1.25,
                            1.0,
                            0.85,
                            0.95,
                            1.25,
                        ]
                    )
                    model_params['temperatures'] = TPprofile(
                        model_params['Tparams'], pressure
                    )

                # ABUNDANCES
                mixratio = {}
                # print('checking for gemli or water', atmosModel)
                if 'Gemli' in atmosModel or 'Water' in atmosModel:
                    model_params['metallicity'] = metallicity_planet_dex
                    model_params['C/O'] = np.log10(
                        CtoO_planet_linear / solarCtoO
                    )
                    mixratio, _, _, _ = crbutil.crbce(
                        pressure,
                        model_params['Teq'],
                        X2Hr=model_params['metallicity'],
                        C2Or=model_params['C/O'],
                    )
                    # print('mixratio!!!', mixratio)
                    # to match gemli molecules, add CO2
                    mixratio['CO2'] = mixratio['N2']
                    # to match gemli molecules, drop N2
                    mixratio.pop('N2')
                    # print('mixratio!!!', mixratio)

                    if 'Water' in atmosModel:
                        molecules = list(mixratio.keys())
                        for molecule in molecules:
                            if molecule != 'H2O':
                                mixratio.pop(molecule)
                        if verbose:
                            print('mixratio just water!!!', mixratio)

                    for molecule, value in mixratio.items():
                        model_params[molecule] = value

                elif 'lowmmw' in atmosModel:
                    # print(' - using a low mmw')
                    model_params['metallicity'] = 0.0  # dex
                    model_params['C/O'] = 0.0  # [C/O] (relative to solar)
                    model_params['N/O'] = 0.0  # [N/O] (relative to solar)
                    model_params['S/O'] = 0.0  # [S/O] (relative to solar)
                else:
                    model_params['metallicity*'] = metallicity_star_dex
                    # model_params['metallicity'] = metallicity_star_dex + metallicity_planet_dex
                    # stellar metallicity has already been added (in metallicity.py)
                    model_params['metallicity'] = metallicity_planet_dex

                    # model_params['metallicity'] = 0.0
                    # print('model_params metallicity SET BY HAND!!',
                    #    model_params['metallicity'])

                    # planet C/O ratio is assumed to be solar
                    #  (0.54951 is the default in ACEChemistry, so it actually has no effect)
                    # actually, let's consider a distribution of C/O, as done for FINESSE
                    model_params['C/O'] = np.log10(
                        CtoO_planet_linear / solarCtoO
                    )
                    # print('C/O model param',model_params['C/O'])
                    if runtime['ariel_simspectrum_CtoOdaSilva']:
                        model_params['N/O'] = ancil_params['NO*']
                    else:
                        model_params['N/O'] = 0
                    model_params['S/O'] = 0

                # check whether this planet+metallicity combo is convergent/bound atmosphere
                _, _, Hs = calc_mmw_Hs(
                    pressure,
                    eqtemp,
                    model_params['logg'],
                    X2Hr=model_params['metallicity'],
                    useTEA=useTEA,
                )
                HoverRp = Hs / (model_params['Rp'] * sscmks['Rjup'])
                # skip non-converging atmospheres!!
                # this limit corresponds to the maximum scale height
                #   allowing for ~1e11 pressure range
                # (our actual range is typically 10 bar to 1 microbar,
                #   which requires 0.06 max H/R)
                if HoverRp > 0.04:
                    log.warning(
                        '--< WARNING UNBOUND ATMOS: %s %s ; scale height / planet radius = %s %s >--',
                        target,
                        planet_letter,
                        HoverRp,
                        atmosModel,
                    )

                fluxDepth_by_molecule = {}
                moleculeProfiles = {}

                if 'cerberus' in atmosModel:
                    # CLOUD PARAMETERS
                    if 'Noclouds' in atmosModel:
                        # locate cloud deck very deep (1000 bars)
                        model_params['CTP'] = 3.0
                        # small number (log scale) means essentially no haze
                        model_params['HScale'] = -10.0
                        model_params['HLoc'] = 0.0
                        model_params['HThick'] = 0.0
                    else:
                        # CLOUD TOP PRESSURE
                        # model_params['CTP'] = -2.  # 0.01 bar = 10 mbar
                        # HAZE SCAT CROSS SECTION SCALE FACTOR
                        # model_params['HScale'] = 0.  # some haze (1x times the nominal Jupiter model)
                        # model_params['HLoc'] = 0.
                        # model_params['HThick'] = 0.

                        # use the median from Estrella 2022 or a random selection?
                        if runtime['ariel_simspectrum_randomCloudProperties']:
                            # make sure that random cloud properties are fixed between runs
                            np.random.seed(intFromTarget + 123456)
                            cloudParams = randomCloudParameters()
                            for paramName in [
                                'CTP',
                                'HScale',
                                'HLoc',
                                'HThick',
                            ]:
                                model_params[paramName] = cloudParams[paramName]
                        else:
                            # median values from Estrela et al 2022, Table 2 (TEC column)
                            cloudParams = fixedCloudParameters()
                            for paramName in [
                                'CTP',
                                'HScale',
                                'HLoc',
                                'HThick',
                            ]:
                                model_params[paramName] = cloudParams[paramName]

                    wavelength_um = ariel_instrument['wavelength']

                    if not xslib['STATUS'][-1]:
                        tempspc = {
                            'data': {
                                planet_letter: {
                                    'WB': ariel_instrument['wavelength'],
                                    'WBlo': ariel_instrument['wavelow'],
                                    'WBhi': ariel_instrument['wavehigh'],
                                }
                            }
                        }
                        if verbose:
                            print('CALCulating cross-sections START')
                        _ = myxsecs(tempspc, runtime, xslib)
                        if verbose:
                            print('CALCulating cross-sections DONE')
                            pass
                        pass
                    else:
                        # make sure that it exists for this planet letter
                        if planet_letter in xslib['data']:
                            # print('XSLIB ALREADY CALCULATED',planet_letter)
                            pass
                        else:
                            # print('XSLIB TRANSFERRED TO NEW PLANETLETTER')
                            existingPlanetLetter = list(xslib['data'].keys())[
                                -1
                            ]
                            # print('existingPlanetLetter',existingPlanetLetter)
                            xslib['data'][planet_letter] = xslib['data'][
                                existingPlanetLetter
                            ]

                    if 'HIRES' in atmosModel:
                        # Switch to a higher resolution wavelength grid
                        #  (use the same grid as in xslib)
                        #
                        # print('increasing # waves from', len(wavelength_um))
                        # nugridhires = np.logspace(
                        #    np.log10(199.9932685482632),
                        #    np.log10(33333.333333333336),
                        #    76744,
                        # )
                        # wavelength_um = (1e4 / nugridhires)[::-1]
                        thisxslib = xslib['data'][planet_letter]['XSECS']
                        species = list(thisxslib.keys())
                        # the molecules/atoms should all have the same NUgrid
                        # so just pick the first one and use that for hires calc
                        # print('   species[0]',species[0])
                        wavelength_um = (
                            1e4 / thisxslib[species[0]]['SPLNUhires'][::-1]
                        )
                        # print('increasing # waves to  ', len(wavelength_um))
                        # print('wave span', wavelength_um[0], wavelength_um[-1])
                        hiresXSlib = True
                    else:
                        hiresXSlib = False
                    (
                        fluxDepth,
                        fluxDepth_by_molecule,
                        pressures,
                        opticalDepthProfiles,
                        moleculeProfiles,
                    ) = make_cerberus_atmos(
                        runtime,
                        wavelength_um,
                        model_params,
                        xslib,
                        planet_letter,
                        chemistry=chemistry,
                        teagrid=teagrid,
                        mixratios=mixratio,
                        hiresXSlib=hiresXSlib,
                    )
                    # pressures should be the same thing as pressure
                    if np.any(pressures != pressure):
                        print('ERROR: pressure grids dont match!')

                    # save the mixing ratios for this model
                    # (to compare against FREE chemistry case (especially gemli)
                    # only calculate here if it's not set already as fixed value
                    if not mixratio:
                        if useTEAgrid:
                            grid_points = np.column_stack(
                                (
                                    model_params['temperatures'],
                                    pressure,
                                    10.0 ** model_params['metallicity']
                                    * np.ones(pressure.size),
                                    0.55
                                    * 10.0 ** model_params['C/O']
                                    * np.ones(pressure.size),
                                )
                            )
                            mixratioprofiles = {}
                            for molecule, interp in interp_tea.items():
                                # print('molecule', molecule)
                                # interp = interp_tea[molecule]
                                mxr = interp(grid_points)
                                mixratioprofiles[molecule] = mxr

                            mixratio = {}
                            for (
                                molecule,
                                mixratioprofile,
                            ) in mixratioprofiles.items():
                                mixratio[molecule] = mixratioprofile
                                # Don't average the mixratio?
                                # mixratio[molecule] = np.log10(
                                #    np.mean(10.0 ** mixratioprofile)
                                # )

                        elif useTEA:
                            # T = model_params['Teq']
                            # tempCoeffs = [0, T, 0, 1, 0, -1, 1, 0, -1, 1]
                            mixratioprofiles = crbutil.calcTEA(
                                model_params['temperatures'],
                                # tempCoeffs,
                                pressure,
                                metallicity=10.0 ** model_params['metallicity'],
                                C_O=0.55 * 10.0 ** model_params['C/O'],
                            )
                            mixratio = {}
                            for molecule in mixratioprofiles:
                                mixratio[molecule] = mixratioprofiles[molecule]
                                # Don't average the mixratio?
                                # mixratio[molecule] = np.log10(
                                #    np.mean(10.0 ** mixratioprofiles[molecule])
                                # )
                        else:
                            mixratio, _, _, _ = crbutil.crbce(
                                pressure,
                                model_params['Teq'],
                                X2Hr=model_params['metallicity'],
                                C2Or=model_params['C/O'],
                                # X2Hr=10.0 ** model_params['metallicity'],
                                # C2Or=0.55 * 10.0 ** model_params['C/O'],
                            )
                        # print('mixratio!', useTEA, mixratio)

                elif 'taurex' in atmosModel:
                    log.error('ERROR: taurex no longer an option')
                else:
                    log.error('ERROR: unknown model')

                # bads = np.where(np.isnan(fluxDepth))
                # if len(bads[0]) > 0:
                #    print(
                #        '   bad fluxDepths:',
                #        len(bads[0]),
                #        'out of',
                #        len(fluxDepth),
                #    )

                # REBIN to the Ariel spectral resolution
                wavelength_um_rebin = []
                fluxDepth_rebin = []
                fluxDepth_by_molecule_rebin = {}
                molecules = fluxDepth_by_molecule.keys()
                for molecule in molecules:
                    fluxDepth_by_molecule_rebin[molecule] = []
                for wavelow, wavehigh in zip(
                    ariel_instrument['wavelow'],
                    ariel_instrument['wavehigh'],
                ):
                    thisWaveBin = np.where(
                        (wavelength_um >= wavelow) & (wavelength_um <= wavehigh)
                    )
                    fluxDepth_rebin.append(np.average(fluxDepth[thisWaveBin]))
                    wavelength_um_rebin.append(
                        np.average(wavelength_um[thisWaveBin])
                    )
                    for molecule in molecules:
                        # print('molecule:',molecule)
                        fluxDepth_by_molecule_rebin[molecule].append(
                            np.average(
                                fluxDepth_by_molecule[molecule][thisWaveBin]
                            )
                        )

                wavelength_um_rebin = np.array(wavelength_um_rebin)
                fluxDepth_rebin = np.array(fluxDepth_rebin)

                for molecule in molecules:
                    fluxDepth_by_molecule_rebin[molecule] = np.array(
                        fluxDepth_by_molecule_rebin[molecule]
                    )
                # print ('Nan check on raw',np.isnan(np.max(fluxDepth)))
                # print ('Nan check on rebin',np.isnan(np.max(fluxDepth_rebin)))

                # ADD OBSERVATIONAL NOISE TO THE TRUE SPECTRUM
                # set the random seed so instrument noise is fixed for each planet
                np.random.seed(intFromTarget + 1234567)
                fluxDepth_observed = fluxDepth_rebin + np.random.normal(
                    scale=uncertainties
                )

                # SAVE THE RESULTS
                # if planet_letter not in out['data'].keys():
                #    out['data'][planet_letter] = {}

                # careful - ES and ESerr are supposed to be radii, not transit dept
                #  need to take a sqrt of them
                # careful2 - watch out for sqrt of negative numbers
                signedSqrt = np.sign(fluxDepth_observed) * np.sqrt(
                    np.abs(fluxDepth_observed)
                )
                # move WB location down a level (it is independent of atmosModel)
                out['data'][planet_letter]['WB'] = wavelength_um_rebin
                out['data'][planet_letter][atmosModel] = {
                    # 'WB':wavelength_um_rebin,
                    'ES': signedSqrt,
                    'ESerr': 0.5 * uncertainties / signedSqrt,
                }

                # save the mixing ratio (to compare against gemli free chemistry)
                out['data'][planet_letter][atmosModel]['mixratio'] = mixratio
                # print('mixratio saved at the bottom', mixratio)

                # cerberus also wants the scale height, to normalize the spectrum
                #  keep Hs as it's own param (not inside of system_ or model_param
                #   so that it matches the formatting for regular spectra itk)
                #
                # rescale the scale height, for scaling plot axes
                Hs_forplot = Hs / (model_params['R*'] * sscmks['Rsun'])
                out['data'][planet_letter][atmosModel]['Hs'] = Hs_forplot

                # save the true spectrum (both raw and binned)
                out['data'][planet_letter][atmosModel]['true_spectrum'] = {
                    'fluxDepth': fluxDepth_rebin,
                    'wavelength_um': wavelength_um_rebin,
                    'fluxDepth_norebin': fluxDepth,
                    'wavelength_norebin': wavelength_um,
                }

                # also save the Tier level and the number of visits; add these to the plot
                out['data'][planet_letter][atmosModel]['tier'] = tier
                out['data'][planet_letter][atmosModel]['visits'] = visits

                # save the parameters used to create the spectrum. some could be useful
                # should save both observed value and truth with scatter added in
                #  'system_params' = the info in system() task
                #  'model_params' = what is actually used to create forward model
                out['data'][planet_letter][atmosModel]['system_params'] = {
                    'R*': system_params['R*'],
                    'T*': system_params['T*'],
                    'Rp': system_params[planet_letter]['rp'],
                    'Teq': system_params[planet_letter]['teq'],
                    'Mp': system_params[planet_letter]['mass'],
                }

                out['data'][planet_letter][atmosModel][
                    'model_params'
                ] = model_params.copy()
                # if testTarget:
                #    print('model_params in ariel:', model_params)

                # convert to percentage depth (just for plotting, not for the saved results)
                fluxDepth = 100 * fluxDepth
                fluxDepth_rebin = 100 * fluxDepth_rebin
                fluxDepth_observed = 100 * fluxDepth_observed
                # careful - uncertainties are reused, so don't change them permanently
                uncertainties_percent = 100 * uncertainties
                molecules = list(fluxDepth_by_molecule_rebin.keys())
                for molecule in molecules:
                    fluxDepth_by_molecule_rebin[molecule] = (
                        fluxDepth_by_molecule_rebin[molecule] * 100
                    )
                out['data'][planet_letter][atmosModel]['plot_simspectrum'] = (
                    plot_spectrum(
                        target,
                        planet_letter,
                        tier,
                        visits,
                        wavelength_um_rebin,
                        fluxDepth_rebin,
                        fluxDepth_observed,
                        uncertainties_percent,
                        molecules,
                        fluxDepth_by_molecule_rebin,
                        out['data'][planet_letter][atmosModel]['Hs'],
                        wavelength_um_raw=wavelength_um,  # option for raw HIRES
                        fluxDepth_raw=fluxDepth,
                        # verbose=False,
                        verbose=verbose,
                    )
                )
                out['data'][planet_letter][atmosModel][
                    'plot_simspectrum_topmolecules'
                ] = plot_spectrum_topmolecules(
                    target,
                    planet_letter,
                    tier,
                    visits,
                    wavelength_um_rebin,
                    ariel_instrument['wavelow'],
                    ariel_instrument['wavehigh'],
                    fluxDepth_rebin,
                    fluxDepth_observed,
                    uncertainties_percent,
                    molecules,
                    fluxDepth_by_molecule_rebin,
                    out['data'][planet_letter][atmosModel]['Hs'],
                    # verbose=False,
                    verbose=verbose,
                )
                out['data'][planet_letter][atmosModel]['plot_depthprobed'] = (
                    plot_depthprobed(
                        target,
                        planet_letter,
                        model_params,
                        wavelength_um,
                        # wavelength_um_rebin,
                        pressure,
                        opticalDepthProfiles,
                        # verbose=False,
                        verbose=verbose,
                    )
                )
                out['data'][planet_letter][atmosModel][
                    'plot_vertical_profiles'
                ] = plot_vertical_profiles(
                    target,
                    planet_letter,
                    moleculeProfiles,
                    pressure,
                    temperature=model_params['temperatures'],
                    # verbose=False,
                    verbose=verbose,
                )

                completed_at_least_one_planet = True

    # print('completed_at_least_one_planet',completed_at_least_one_planet)
    if completed_at_least_one_planet:
        out['STATUS'].append(True)

    return out['STATUS'][-1]


# ------------------------- ------------------------------------------
