'''ariel forward_models ds'''

# Heritage code shame:
# pylint: disable=invalid-name
# pylint: disable=too-many-arguments,too-many-locals,too-many-positional-arguments

# import os
# import excalibur
import numpy as np
import excalibur.system.core as syscore
from excalibur.cerberus.core import hazelib

# from excalibur.cerberus.forward_model import crbmodel
from excalibur.cerberus.forward_model import crbFM


# ----------------------------------------------------------------------------------------------
def make_cerberus_atmos(
    runtime,
    wavelength_um,
    model_params,
    xslib,
    planet_letter,
    chemistry='TEC',
    teagrid=None,
    mixratios=None,
    hiresXSlib=False,
    improvedBoundaryCondition=True,
    extendedBoundaryCondition=False,
    verbose=False,
):
    '''
    Create a simulated spectrum using the code that's better than the other ones
    '''
    # print('modelparams', model_params)

    # EQUILIBRIUM TEMPERATURE
    Teq = model_params['Teq']
    if 'Tparams' not in model_params:
        model_params['Tparams'] = None
    if np.all(model_params['Tparams'] is not None):
        Teq = model_params['Tparams']

    # CLOUD/HAZE PARAMETERS
    ctp = model_params['CTP']
    hazescale = model_params['HScale']
    hazeloc = model_params['HLoc']
    hazethick = model_params['HThick']

    # ABUNDANCES
    if mixratios:
        # use the given mixing ratios
        tceqdict = None
    else:
        # equilibrium chemistry
        tceqdict = {}
        tceqdict['XtoH'] = model_params['metallicity']
        tceqdict['CtoO'] = model_params['C/O']
        tceqdict['NtoO'] = 0
        tceqdict['StoO'] = 0
        # print('cloudfree forward model input chem =', tceqdict)

    ssc = syscore.ssconstants(mks=True)
    rp0 = model_params['Rp'] * ssc['Rjup']  # MK
    # orbp = {
    #    'R*': model_params['R*'],
    #    planet_letter: {'logg': model_params['logg']},
    # }
    # model_params doesn't have same structure as system.finalize info
    #  there's no planet_letter dictionary, so one mod needed for planet logg
    model_params[planet_letter] = {'logg': model_params['logg']}

    crbhzlib = {'PROFILE': []}
    # hazedir = os.path.join(excalibur.context['data_dir'], 'CERBERUS/HAZE')
    # print('hazedir: ',hazedir)
    hazelib(crbhzlib)
    # print('haze lib',crbhzlib)

    # CERBERUS FORWARD MODEL
    fmc = crbFM().crbmodel(
        Teq,
        ctp,
        hazescale=float(hazescale),
        hazeloc=float(hazeloc),
        hazethick=float(hazethick),
        hzlib=crbhzlib,
        chemistry=chemistry,
        tea_data=teagrid,
        cheq=tceqdict,
        mixratio=mixratios,
        rp0=rp0,
        xsecs=xslib['data'][planet_letter]['XSECS'],
        wgrid=wavelength_um,
        planet=planet_letter,
        orbp=model_params,
        hitemplist=runtime['cerberus_crbmodel_HITEMPmolecules'].molecules,
        cialist=runtime['cerberus_crbmodel_HITRANmolecules'].molecules,
        xmollist=runtime['cerberus_crbmodel_EXOMOLmolecules'].molecules,
        atomlist=runtime['cerberus_crbmodel_atoms'].molecules,
        nlevels=runtime['cerberus_crbmodel_nlevels'].value(),
        Hsmax=runtime['cerberus_crbmodel_Hsmax'].value(),
        solrad=runtime['cerberus_crbmodel_solrad'].value(),
        break_down_by_molecule=True,
        # TEMP FOR DEBUGGING (retrievals already do this faster version)
        # break_down_by_molecule=False,
        hiresXSlib=hiresXSlib,
        improvedBoundaryCondition=improvedBoundaryCondition,
        extendedBoundaryCondition=extendedBoundaryCondition,
        verbose=verbose,
    )

    return (
        fmc.spectrum,
        fmc.breakdown_by_molecule,
        fmc.pressureGrid,
        fmc.opticalDepthProfiles,
        fmc.moleculeProfiles,
    )
