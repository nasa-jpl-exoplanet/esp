'''cerberus forward_model ds'''

# Heritage code shame:
# pylint: disable=invalid-name,no-member
# pylint: disable=too-many-arguments,too-many-branches,too-many-lines,too-many-locals,too-many-positional-arguments,too-many-statements,too-many-nested-blocks

import os
import numpy as np
import matplotlib.pyplot as plt
import scipy.constants as cst
from scipy.interpolate import interp1d as itp
import logging

import scipy.special as scipyspecial

from deprecated import deprecated

import excalibur

import excalibur.system.core as syscore

from excalibur.util.cerberus import crbce, calcTEA, getmmw

from excalibur.cerberus.fmcontext import ctxtinit

log = logging.getLogger(__name__)

# this doesn't change results at all; just needed to avoid undefined-variable pylint
ctxt = ctxtinit()


# --------------------------------------------------------------------
# -- CERBERUS FORWARD MODEL ------------------------------------------
class crbFM:
    '''
    Joe Docstring
    '''

    def __init__(self):
        '''
        Init
        '''
        self.__spectrum = np.empty(0)
        self.__breakdown_by_molecule = {}
        self.__moleculeProfiles = {}
        self.__opticalDepthProfiles = {}
        self.__pressureGrid = np.empty(0)

    def crbmodel(
        self,
        temp,
        cloudtp,
        cheq=None,
        mixratio=None,
        hazescale=0.0,
        hazethick=1.0,
        hazeslope=-4.0,
        hazeloc=None,
        hazeprof='AVERAGE',
        hzlib=None,
        chemistry=None,
        planet=None,
        rp0=None,
        orbp=None,
        wgrid=None,
        xsecs=None,
        hitemplist=None,
        cialist=None,
        xmollist=None,
        atomlist=None,
        nlevels=None,
        Hsmax=None,
        solrad=None,
        break_down_by_molecule=False,
        logx=False,
        verbose=False,
        debug=False,
        atom_data=None,
        tea_data=None,
        hiresXSlib=False,
        improvedBoundaryCondition=True,
        extendedBoundaryCondition=False,
    ):
        '''
        G. ROUDIER: Cerberus forward model probing up to 'Hsmax' scale heights from solid
        radius solrad evenly log divided amongst nlevels steps
        - TP profile
        - VMR profile
        - MMW profile
        '''

        if planet is None:
            planet = ctxt.planet
        if orbp is None:
            orbp = ctxt.orbp
        if hitemplist is None:
            hitemplist = ctxt.hitemplist
            if hitemplist is None:
                # hitemplist = ctxt.runtime.hitemplist
                hitemplist = ctxt.runtime[
                    'cerberus_crbmodel_HITEMPmolecules'
                ].molecules
        if cialist is None:
            cialist = ctxt.cialist
            if cialist is None:
                # cialist = ctxt.runtime.cialist
                cialist = ctxt.runtime[
                    'cerberus_crbmodel_HITRANmolecules'
                ].molecules
        if xmollist is None:
            xmollist = ctxt.xmollist
            if xmollist is None:
                # xmollist = ctxt.runtime.xmollist
                xmollist = ctxt.runtime[
                    'cerberus_crbmodel_EXOMOLmolecules'
                ].molecules
        if atomlist is None:
            atomlist = ctxt.atomlist
            if atomlist is None:
                # atomlist = ctxt.runtime.atomlist
                atomlist = ctxt.runtime['cerberus_crbmodel_atoms'].molecules
        if nlevels is None:
            nlevels = ctxt.nlevels
            if nlevels is None:
                # nlevels = ctxt.runtime.nlevels
                nlevels = ctxt.runtime['cerberus_crbmodel_nlevels'].value()
        if Hsmax is None:
            Hsmax = ctxt.Hsmax
            if Hsmax is None:
                # Hsmax = ctxt.runtime.Hsmax
                Hsmax = ctxt.runtime['cerberus_crbmodel_Hsmax'].value()
        if solrad is None:
            solrad = ctxt.solrad
            if solrad is None:
                # solrad = ctxt.runtime.solrad
                solrad = ctxt.runtime['cerberus_crbmodel_solrad'].value()
        if rp0 is None:
            rp0 = ctxt.rp0
        if xsecs is None:
            xsecs = ctxt.xsl['data'][ctxt.planet]['XSECS']
        if wgrid is None:
            wgrid = np.array(ctxt.spc['data'][ctxt.planet]['WB'])
        if hzlib is None:
            hzlib = ctxt.hzlib
        if chemistry is None:
            chemistry = ctxt.chemistry

        ssc = syscore.ssconstants(mks=True)

        if Hsmax in [666]:
            # GMR DIRTY FOR TEST
            log.info('Cerberus Ariel TEST')
            pmax = 1.0
            pmin = -6.0
            pgrid = np.arange(
                pmin,
                pmax + (pmax - pmin) / nlevels,
                (pmax - pmin) / (nlevels - 1),
            )
            pgrid = 10 ** (pgrid)
            pass
        else:
            pgrid = np.arange(
                np.log(solrad) - Hsmax,
                np.log(solrad) + Hsmax / nlevels,
                Hsmax / (nlevels - 1),
            )
            pgrid = np.exp(pgrid)
            pass
        pressure = pgrid[::-1]
        dPoverP = (pressure[1] - pressure[0]) / pressure[0]

        temp = np.array(temp)
        if temp.ndim:
            tpp = temp
        else:
            tpp = np.array([float(temp)] * nlevels)
            pass
        # option for non-isothermal T-P profile
        #  if the temperature array has just a handful of elements,
        #  then it's actually the parameters for a T-P profile
        if len(tpp) not in [int(nlevels)]:
            tpp = TPprofile(temp, pressure)
            pass
        # verify that the temperature array has the right length (nlevels)
        if len(tpp) not in [int(nlevels)]:
            log.error(
                '!!! >--< TP PROFILE != PRESSURE GRID: %s nlevels', nlevels
            )
            pass

        mixratioprofiles = {}
        if not mixratio:
            # chemical equilibrium case
            if cheq is None:
                log.error('!!! >--< Neither mixratio nor cheq are defined')
                pass
            if chemistry.startswith('TEC'):
                if verbose:
                    print('using old TEC chemistry for forward model')
                # log.warning('using old TEC chemistry for forward model')
                mixratio, mixratioprofiles, fH2, fHe = crbce(
                    pressure,
                    tpp,
                    C2Or=cheq['CtoO'],
                    X2Hr=cheq['XtoH'],
                    N2Or=cheq['NtoO'],
                    S2Or=cheq['StoO'],
                )
                mmw, fH2, fHe = getmmw(
                    mixratio,
                    protosolar=False,
                    fH2=fH2,
                    fHe=fHe,
                )
                pass
            elif chemistry.startswith('TEA'):
                interp_tea = excalibur.cerberus.forward_model.ctxt.interp_tea
                if interp_tea is None and tea_data is not None:
                    if verbose:
                        print('using external TEA grid')
                    # log.info('using external TEA grid')
                    # option to pass in tea grid when used outside of the pipeline
                    # also used for ariel-sim call, which doesn't use context
                    interp_tea = tea_data
                    pass
                if interp_tea is None:
                    if verbose:
                        print('using full=slow TEA calculation')
                    # log.info('using full=slow TEA calculation')
                    #  (this one gives a div-by-0 error)
                    # tempCoeffs = [0, temp, 0, 0, 0, 0, 0, 0, 0, 0]
                    #  this is the correct way to pass in to Luke's _make_tp_profile
                    # tempCoeffs = [0, temp, 0, 1, 0, -1, 1, 0, -1, 1]  # isothermal
                    #  but now we're passing in the T array directly, not params for it
                    mixratioprofiles = calcTEA(
                        tpp,
                        # tempCoeffs,
                        pressure,
                        metallicity=10.0 ** cheq['XtoH'],
                        C_O=0.55 * 10.0 ** cheq['CtoO'],
                        # N_O=?? * 10.0 ** cheq['NtoO'],
                        # S_O=?? * 10.0 ** cheq['StoO'],
                    )
                else:
                    if verbose:
                        print('using TEA interpolation grid')
                        print('  checking cheq-XtoH %s', cheq['XtoH'])
                        print('  checking cheq-CtoO %s', cheq['CtoO'])
                    # log.info('using TEA interpolation grid')
                    # log.info('  checking cheq-XtoH %s', cheq['XtoH'])
                    # log.info('  checking cheq-CtoO %s', cheq['CtoO'])

                    # species used for the equilibrium are :
                    # CH4, CO2, CO, H2O, H2, H2S, He, O3, O2, OH,
                    # SO2, HCN, TIO, C2H2, N2, NH3, N2O, NO
                    grid_points = np.column_stack(
                        (
                            tpp,
                            np.log10(pressure),
                            cheq['XtoH'] * np.ones(pressure.size),
                            cheq['CtoO'] * np.ones(pressure.size),
                        )
                    )

                    for molecule, interp in interp_tea.items():
                        # print('molecule', molecule)
                        # interp = interp_tea[molecule]
                        mxr = interp(grid_points)
                        mixratioprofiles[molecule] = mxr
                    pass

                # Not taking the average since the equilibrium
                # changes with the layers
                mixratio = {}
                for molecule, mixratioprofile in mixratioprofiles.items():
                    mixratio[molecule] = mixratioprofile
                    # mixratio[molecule] = np.median(mixratioprofile)
                    # print('median mixratio',molecule,np.median(mixratioprofile),
                    #      np.nanmedian(mixratioprofile))
                    pass
                mmw, fH2, fHe = getmmw(mixratio)

                if 'ozone' in chemistry:
                    if 'O3' not in mixratio:
                        log.error('O3 not selected for ozone model!!')

                    # add in ozone, but keep the same total metallicity
                    originalmetals = 0
                    for molecule in mixratio:
                        originalmetals += 10.0 ** mixratio[molecule]

                    # print(' ozone mixratio before', mixratio['O3'])
                    mixratio['O3'] = mixratio['O3'] * 0 + 2.0
                    # mixratio['O3'] = mixratio['O3'] * 0 + 5.0
                    # mixratio['O3'] = mixratio['O3'] * 0 + 7.0

                    # totalmetals = 0
                    # for molecule in mixratio:
                    #     totalmetals += 10.0 ** mixratio[molecule]

                    newsum = originalmetals + 10.0 ** mixratio['O3']

                    for molecule in mixratio:
                        mixratio[molecule] -= np.log10(newsum / originalmetals)
                    # totalmetals = 0
                    # for molecule in mixratio:
                    #    totalmetals += 10.0 ** mixratio[molecule]

                    mmw, fH2, fHe = getmmw(mixratio)
                    if verbose:
                        print('mmw', np.median(mmw))
                        for molecule, amounts in mixratio.items():
                            print('mixing ratios', molecule, np.median(amounts))
                            pass
                        pass
                    pass
                pass
            else:
                fH2 = 0
                fHe = 0
                mixratio = {}
                mixratioprofiles = {}
                mmw = 1
                log.error('!!! >--< UNKNOWN CHEM MODEL: %s', chemistry)
                pass

            pass
        else:
            # DISEQ case
            mmw, fH2, fHe = getmmw(mixratio)

            # mixing ratio is a fixed value for all atmospheric pressures
            for molecule in mixratio:
                mixratioprofiles[molecule] = np.full(
                    (len(pressure)), mixratio[molecule]
                )
                pass
            pass

        # make sure that the mixing ratios are 1-d arrays over the pressure grid
        #  (otherwise later calls may get mis-matched broadcasting problems)
        if not np.array(fH2).ndim:
            fH2 = np.array([float(fH2)] * len(tpp))
        if not np.array(fHe).ndim:
            fHe = np.array([float(fHe)] * len(tpp))
        for molecule in mixratio:
            # mixratio[molecule] = np.array(mixratio[molecule])
            if not mixratio[molecule].ndim:
                mixratio[molecule] = np.array(
                    [float(mixratio[molecule])] * len(tpp)
                )

            # verify that the mixratio array has the right length (nlevels)
            if len(mixratio[molecule]) not in [int(nlevels)]:
                log.error(
                    '!!! >--< MIXRATIO PROFILE != PRESSURE GRID: %s nlevels',
                    nlevels,
                )

        mmw = mmw * cst.m_p  # [kg]

        if debug:
            log.info('>-- mmw: %s', mmw * 6.022e26)
            pass

        g = 1e-2 * 10.0 ** float(orbp[planet]['logg'])  # mks conversion
        Hs = cst.Boltzmann * tpp / mmw / g  # [m]

        # some trouble with cold (<300 K) planets.  deal with NaNs
        badHs = np.where(~np.isfinite(Hs))
        Hs[badHs] = 0

        dz = np.abs(Hs * np.log(1.0 + dPoverP))
        z = np.concatenate(([0], np.cumsum(dz[:-1])))

        # vertical integral with varying Hs,mu,logg
        newdz = []
        newz = []
        znow = 0
        for H in Hs:  # Hs here is scale height assuming constant logg
            if len(newz) > 0:
                znow += newdz[-1]

            gFactor = 1  # this gives same as constant-logg case above
            gFactor = ((rp0 + znow) / rp0) ** 2

            newdz.append(np.abs(H * np.log(1.0 + dPoverP) * gFactor))
            newz.append(znow)
        dz = np.array(newdz)
        z = np.array(newz)

        rho = pressure * 1e5 / (cst.Boltzmann * tpp)
        tau, tau_by_molecule, wtau = gettau(
            xsecs,
            tpp,
            mixratio,
            z,
            dz,
            rho,
            rp0,
            pressure,
            wgrid,
            hitemplist,
            cialist,
            xmollist,
            atomlist,
            fH2,
            fHe,
            hazescale,
            hzlib,
            hazeprof,
            hazeslope,
            hazeloc,
            hazethick,
            atom_data,
            break_down_by_molecule=break_down_by_molecule,
            hiresXSlib=hiresXSlib,
            debug=debug,
            improvedBoundaryCondition=improvedBoundaryCondition,
            extendedBoundaryCondition=extendedBoundaryCondition,
        )
        if not break_down_by_molecule:
            tau_by_molecule = {}
            pass
        molecules = tau_by_molecule.keys()
        # SEMI FINITE CLOUD ---------------------------------------------------
        reversep = np.array(pressure[::-1])
        selectcloud = pressure > 10.0**cloudtp
        blocked = False
        if np.all(selectcloud):
            tau = tau * 0
            for molecule in molecules:
                tau_by_molecule[molecule] = tau_by_molecule[molecule] * 0
            blocked = True
            pass
        if not np.all(~selectcloud) and not blocked:
            # 1) find the cloudtop location in the pressure grid
            cloudtopindex = np.max(np.arange(len(pressure))[selectcloud]) + 1

            # 2) set atmos depth to zero for all cells deeper than that
            tau[:cloudtopindex, :] = 0.0
            for molecule in molecules:
                tau_by_molecule[molecule][:cloudtopindex, :] = 0.0

            # 3) interpolate atmos depth within that cell
            # if p was logged so linear spacing, then use faster np.interp
            myspl = itp(reversep, np.asarray(tau)[::-1, :], axis=0)
            tau[cloudtopindex, :] = myspl(10.0**cloudtp)

            for molecule in molecules:
                myspl = itp(
                    reversep,
                    np.asarray(tau_by_molecule[molecule])[::-1, :],
                    axis=0,
                )
                tau_by_molecule[molecule][cloudtopindex, :] = myspl(
                    10.0**cloudtp
                )
            # adjust rp0 based on the cloudtop
            ctpdpress = 10.0**cloudtp - pressure[cloudtopindex]
            ctpdz = np.abs(
                Hs[cloudtopindex]
                / 2.0
                * np.log(1.0 + ctpdpress / pressure[cloudtopindex])
            )
            rp0 += z[cloudtopindex] + ctpdz
        pass

        # note that original version had rp0+z as matrix then multiply by dz after
        geometrygrid = (rp0 + z) * dz
        absorptiongrid = 1.0 - np.exp(-tau)
        atmdepth = (
            2e0 * np.asmatrix(geometrygrid) * np.asmatrix(absorptiongrid)
        ).flatten()
        model = (rp0**2 + atmdepth) / (orbp['R*'] * ssc['Rsun']) ** 2
        # model is a 1xN matrix; it needs to be a 1-d array
        #  otherwise some subsequent * or ** operations fail
        model = np.asarray(model).reshape(-1)
        plotmodel = model.copy()
        model = model[::-1]
        models_by_molecule = {}
        for molecule in molecules:
            absorptiongrid = 1.0 - np.exp(-tau_by_molecule[molecule])
            atmdepth = (
                2e0 * np.asmatrix(geometrygrid) * np.asmatrix(absorptiongrid)
            ).flatten()

            models_by_molecule[molecule] = (rp0**2 + atmdepth) / (
                orbp['R*'] * ssc['Rsun']
            ) ** 2

            # convert matrix to 1-d array
            models_by_molecule[molecule] = np.asarray(
                models_by_molecule[molecule]
            ).reshape(-1)
            models_by_molecule[molecule] = models_by_molecule[molecule][::-1]

        if verbose:
            fig, ax1 = plt.subplots(figsize=(10, 6))
            ax2 = ax1.twiny()

            for k in mixratio.items():
                ax1.plot(pressure * 0 + k[1], pressure, label=k[0])
                pass
            ax1.legend(loc='upper left')

            ax2.plot(tpp, pressure, color='pink', label='Temperature', ls='--')
            ax2.legend(loc='center left')

            plt.semilogy()
            plt.gca().invert_yaxis()
            ax1.set_xlabel('log(VMR) [ppm]')
            ax2.set_xlabel('Temperature [K]')
            ax1.set_ylabel('Pressure [bar]')
            plt.show()

            noatm = np.nanmin(plotmodel)
            rp0hs = np.sqrt(noatm * (orbp['R*'] * ssc['Rsun']) ** 2)

            fig, ax = plt.subplots(figsize=(10, 6))
            axes = [ax, ax.twinx(), ax.twinx()]
            fig.subplots_adjust(left=0.125, right=0.775)
            axes[-1].spines['right'].set_position(('axes', 1.2))
            axes[-1].set_frame_on(True)
            axes[-1].patch.set_visible(False)
            axes[0].plot(wtau, 1e2 * plotmodel)
            axes[0].plot(wtau, plotmodel * 0 + 1e2 * noatm, '--')
            axes[0].set_xlabel('Wavelength $\\lambda$[$\\mu m$]')
            axes[0].set_ylabel('Transit Depth [%]')
            axes[0].get_yaxis().get_major_formatter().set_useOffset(False)
            yaxmin, yaxmax = axes[0].get_ylim()
            ax2min = (
                np.sqrt(1e-2 * yaxmin) * orbp['R*'] * ssc['Rsun'] - rp0hs
            ) / np.nanmean(Hs)
            ax2max = (
                np.sqrt(1e-2 * yaxmax) * orbp['R*'] * ssc['Rsun'] - rp0hs
            ) / np.nanmean(Hs)
            axes[-1].set_ylabel('Transit Depth Modulation [Hs]')
            axes[-1].set_ylim(ax2min, ax2max)
            axes[-1].get_yaxis().get_major_formatter().set_useOffset(False)
            axes[1].set_ylabel('Transit Depth Modulation [ppm]')
            axes[1].set_ylim(
                1e6 * (1e-2 * yaxmin - noatm), 1e6 * (1e-2 * yaxmax - noatm)
            )
            axes[1].get_yaxis().get_major_formatter().set_useOffset(False)
            if logx:
                plt.semilogx()
                plt.xlim([np.min(wtau), np.max(wtau)])
                pass
            plt.show()
            pass
        self.__spectrum = model
        self.__breakdown_by_molecule = models_by_molecule
        self.__pressureGrid = pressure
        self.__moleculeProfiles = mixratioprofiles
        self.__opticalDepthProfiles = tau  # (tau_by_molecule is also available)
        return self

    @property
    def spectrum(self):
        return self.__spectrum

    @property
    def breakdown_by_molecule(self):
        return self.__breakdown_by_molecule

    @property
    def pressureGrid(self):
        return self.__pressureGrid

    @property
    def moleculeProfiles(self):
        return self.__moleculeProfiles

    @property
    def opticalDepthProfiles(self):
        return self.__opticalDepthProfiles


@deprecated(
    'replace crbmodel() with crbFM().crbmodel() and use .spectrum method'
)
def crbmodel(temp, cloudtp, **kwargs):
    log.info('use crbFM class to get additional saved results from crbmodel')
    return crbFM().crbmodel(temp, cloudtp, **kwargs).spectrum


def TPprofile(sparseTgrid, pressures):
    '''
    interpolate a small set of temperatures over the full pressure grid
    '''
    sparsePgrid = np.linspace(
        np.log10(pressures[0]), np.log10(pressures[-1]), len(sparseTgrid)
    )

    # interp requires sparsePgrid to be increasing, so reverse its order
    temperatures = np.interp(
        np.log10(pressures), sparsePgrid[::-1], sparseTgrid[::-1]
    )
    return temperatures


# --------------------------- ----------------------------------------
# -- TAU -- ----------------------------------------------------------
def gettau(
    xsecs,
    temp,
    mixratio,
    z,
    dz,
    rho,
    rp0,
    pressure,
    wgrid,
    hitemplist,
    cialist,
    xmollist,
    atomlist,
    fH2,
    fHe,
    hazescale,
    hzlib,
    hazeprof,
    hazeslope,
    hazeloc,
    hazethick,
    atom_data,
    break_down_by_molecule=False,
    hiresXSlib=False,
    debug=False,
    improvedBoundaryCondition=True,
    extendedBoundaryCondition=False,
):
    '''
    G. ROUDIER: Builds optical depth matrix
    '''

    # SPHERICAL SHELL (PLANE-PARALLEL REMOVED) -----------------------------------
    # MATRICES INIT --------------------------------------------------------------
    Nzones = len(pressure)
    tau = np.zeros((Nzones, wgrid.size))
    tau_by_molecule = {}
    toptau_by_molecule = {}
    analytictau_by_molecule = {}
    # DL ARRAY, Z VERSUS ZPRIME --------------------------------------------------
    zprime = np.broadcast_to(z, (Nzones, Nzones))
    thisz = zprime.T

    dl = np.sqrt(
        np.max(
            ([zprime * 0, (rp0 + zprime + dz) ** 2 - (rp0 + thisz) ** 2]),
            axis=0,
        )
    )
    dl0 = np.sqrt(
        np.max(
            [zprime * 0, (rp0 + zprime) ** 2 - (rp0 + thisz) ** 2],
            axis=0,
        )
    )
    dlarray = dl - dl0

    top_rho = rho[-1]
    # bottom_rho = rho[0]
    # rp0 is in units of meters.  z,dz also
    # print('Rplanet', rp0)  #3e7 = 300km ?!  should be 4.8*Rearth = 3e4 km
    # print('top of atmosphere', z[0],z[-1])  # 4.7e6 = 4700 km
    # print('top of atmosphere', sum(dz))  # ok the last dz is not used, right?
    # Hestimate = np.exp(np.log(z[0] / z[-1]) / 20)   #
    # Rtop = rp0 + z[-1]
    NscaleHeights = np.log(pressure[0] / pressure[-1])
    Hestimate = (z[-1] - z[0]) / NscaleHeights
    # earth scale height is 8.5km.
    #  scale height goes as T/g = T Rp^2 / Mp
    #   M is 25 Mearth; R is 4.8; T is 800 so that predicts H = 22.4 km
    # print('scale height', Hestimate)  # 235 km  way off!
    # oh! ok mean molecular weight is much lower here.  it's like 3.1

    analyticIntegral = np.sqrt(2 * np.pi * Hestimate * (rp0 + z))
    # print('shape', analyticIntegral.shape)

    # GAS ARRAY, ZPRIME VERSUS WAVELENGTH  ---------------------------------------
    for elem in mixratio:
        sigma = None
        mlp = np.array(mixratio[elem])
        if not mlp.ndim:
            mlp = np.array([float(mlp)] * len(pressure))
            pass
        if len(mlp) not in [len(pressure)]:
            log.error('!!! >--< %s VMR PROFILE NOT ON PRESSURE GRID', elem)
            pass
        mmr = 10.0 ** (mlp - 6.0)  # mmr.shape(n_pressure)
        top_mmr = mmr[-1]
        if elem not in xsecs:
            # TEA species might not have cross-sections calculated
            if elem in ['H2', 'He', 'Ne']:
                # ignore missing xsecs for molecules without strong features
                pass
            elif elem in ['Fe', 'Mg', 'Si', 'FeO', 'FeS', 'SiO']:
                # we don't have cross-sections for these; strength unknown
                # EXOMOL has SiO  https://exomol.com/data/molecules/SiO/
                pass
            else:
                if elem in atomlist:
                    log.error(
                        'ERROR! atom should be done inside xslib now! %s', elem
                    )
                    interp_atom = (
                        excalibur.cerberus.forward_model.ctxt.atom_xsec
                    )
                    if interp_atom is None:
                        interp_atom = atom_data

                    if interp_atom is not None:
                        # interpolator loading, the interpolation is made on temperature and
                        # pressure but not on the wavelengths
                        # The wavelengths have to be the nods of the grid used for interpolation
                        # The grid I commited the first time was for JWST in terms of wavelength
                        sigma, lsig = getatomxs(
                            temp,
                            pressure,
                            wgrid,
                            interp_atom[elem],
                        )
                    pass
                else:
                    log.error(
                        'MISSING CROSS-SECTION: add this molecule to xslib (via runtime EXOMOL)  %s',
                        elem,
                    )
                    pass
                pass
            pass
        else:
            if elem in hitemplist or elem in xmollist:
                if hiresXSlib and (elem in xmollist):
                    # hires EXOMOL interpolator is a function of T and P
                    # TandmaybeP = list(zip(pressure, temp))

                    # TEMPORARY WAY TO HANDLE UPPER EDGE TO P-GRID (.hdf files)
                    pressuremod = np.maximum(pressure, 1.0e-5)
                    # hmm, no effect!?
                    TandmaybeP = list(zip(pressuremod, temp))
                else:
                    # original lores EXOMOL is a function of only T
                    # HITEMP is only a function of T, even if hires
                    TandmaybeP = temp

                sigma, lsig = getxmolxs(
                    TandmaybeP, xsecs[elem], hiresXSlib=hiresXSlib
                )  # cm^2/mol
                if sigma.shape[0] != wgrid.size:
                    # print('FLIPPING THIS SIGMA', elem)
                    sigma = sigma.T
                # else:
                #    print('NOT FLIPPING THIS SIGMA', elem)

                # special inclusion of the Hartley-band cross-section for ozone
                if elem == 'O3':
                    supplementaldir = os.path.join(
                        excalibur.context['data_dir'], 'CERBERUS/SUPPLEMENT/'
                    )
                    filename = 'O3_VIS_UV.txt'
                    with open(
                        os.path.join(supplementaldir, filename),
                        'r',
                        encoding='utf-8',
                    ) as f:
                        filedata = f.readlines()
                        f.close()
                    ozoneUVdata = {'wavelength': [], 'xsec': []}
                    for data in filedata:
                        columns = data.replace('\n', '').split(' ')
                        ozoneUVdata['wavelength'].append(float(columns[0]))
                        ozoneUVdata['xsec'].append(float(columns[1]))
                    # print('ozone data', ozoneUVdata)
                    # convert nm to micron
                    ozoneUVdata['wavelength'] = (
                        np.array(ozoneUVdata['wavelength']) / 1000.0
                    )
                    # print('wavelength range for ozone opacity table',
                    #      ozoneUVdata['wavelength'][0],
                    #      ozoneUVdata['wavelength'][-1])
                    # units for the cross-section?!
                    ozoneUVdata['xsec'] = np.array(ozoneUVdata['xsec'])
                    for inu, nu in enumerate(lsig):
                        wave = 1.0e4 / nu
                        iwave = np.where(ozoneUVdata['wavelength'] > wave)[0]
                        # print('  iwave', wave, iwave)
                        if len(iwave) > 0:
                            # print('check', wave, iwave[0], len(ozoneUVdata['wavelength']))
                            if 0 <= iwave[0] < len(ozoneUVdata['wavelength']):
                                sigma[inu] += ozoneUVdata['xsec'][iwave[0]]
                        #    else:
                        #        print('spectrum shorter than opacity table', wave)
                        # else:
                        #    print('spectrum longer than opacity table', wave)
            else:
                log.warning(
                    'UNUSUAL: molecule %s has cross-sections, but it is not included in the spectrum',
                    elem,
                )

        if sigma is not None:
            if True in (sigma < 0):
                sigma[sigma < 0] = 0e0
                pass
            if True in ~np.isfinite(sigma):
                sigma[~np.isfinite(sigma)] = 0e0
                pass
            sigma = sigma * 1e-4  # m^2/mol

            # breaking out opacity doesn't help with NaN overflow problem
            # opacity = mmr * sigma
            # tau_by_molecule[elem] = (rho * opacity).T
            tau_by_molecule[elem] = (rho * mmr * sigma).T

            # for a few targets there is some NaN trouble for trace species
            # e.g. TOI-715 with Teq~=235K
            # these NaN's should be zero
            badtau = np.where(~np.isfinite(tau_by_molecule[elem]))
            tau_by_molecule[elem][badtau] = 0

            tau = tau + tau_by_molecule[elem]

            top_sigma = sigma[:, -1]
            # this is a 1-D array, not 3-D.  just a function of wavelength
            toptau_by_molecule[elem] = top_rho * top_mmr * top_sigma
            # print('  shape check',top_rho.shape,sigma.shape,top_mmr.shape)
            # print('toptau shape', toptau_by_molecule[elem].shape) #103
            badtau = np.where(~np.isfinite(toptau_by_molecule[elem]))
            toptau_by_molecule[elem][badtau] = 0

            if extendedBoundaryCondition:
                # analytictau = analyticIntegral * rho * top_mmr * top_sigma
                # print(analyticIntegral.shape,
                #      rho.shape,
                #      mmr.shape,
                #      sigma.shape)

                # two options: use the full range of sigma
                #  or, to be fair, just use the 50th element to match below
                # ok also mmr should just take the top value, if it's true B.C.
                analytictau_by_molecule[elem] = (
                    analyticIntegral[:, np.newaxis]
                    * rho[:, np.newaxis]
                    * mmr[:, np.newaxis][49, :][np.newaxis, :]
                    * sigma.T[49, :][np.newaxis, :]
                )
                # print('anal shape', analytictau_by_molecule[elem].shape)

                badtau = np.where(~np.isfinite(analytictau_by_molecule[elem]))
                analytictau_by_molecule[elem][badtau] = 0
            pass
        pass

    # CIA ARRAY, ZPRIME VERSUS WAVELENGTH  ---------------------------------------
    for cia in cialist:
        if cia == 'H2-H2':
            f1 = fH2
            f2 = fH2
        elif cia == 'H2-He':
            f1 = fH2
            f2 = fHe
        elif cia == 'H2-H':
            f1 = fH2
            f2 = fH2 * 2.0
        elif cia == 'He-H':
            f1 = fHe
            f2 = fH2 * 2.0
        else:
            log.warning(
                '--< CERBERUS gettau(): UNEXPECTED CIA SPECIES %s >--', cia
            )
            f1 = 0
            f2 = 0
            pass
        # HITRAN RICHARD ET AL. 2012
        sigma, lsig = getciaxs(
            temp, xsecs[cia], hiresXSlib=hiresXSlib
        )  # cm^5/mol^2
        sigma = np.array(sigma) * 1e-10  # m^5/mol^2
        if True in (sigma < 0):
            sigma[sigma < 0] = 0e0
            pass
        if True in ~np.isfinite(sigma):
            sigma[~np.isfinite(sigma)] = 0e0
            pass

        top_sigma = sigma[:, -1]
        top_f1 = np.array(f1)[-1]
        top_f2 = np.array(f2)[-1]
        toptau_by_molecule[cia] = top_f1 * top_f2 * top_sigma * top_rho**2
        badtau = np.where(~np.isfinite(toptau_by_molecule[cia]))
        toptau_by_molecule[cia][badtau] = 0

        tau_by_molecule[cia] = (f1 * f2 * sigma * rho**2).T
        badtau = np.where(~np.isfinite(tau_by_molecule[cia]))
        tau_by_molecule[cia][badtau] = 0

        tau = tau + tau_by_molecule[cia]
        pass

    # H2 RAYLEIGH ARRAY, ZPRIME VERSUS WAVELENGTH  -------------------------------
    # NAUS & UBACHS 2000
    slambda0 = 750.0 * 1e-3  # microns
    sray0 = 2.52 * 1e-28 * 1e-4  # m^2/mol
    sigma = sray0 * (wgrid[::-1] / slambda0) ** (-4e0)

    top_fH2 = np.array(fH2)[-1]
    toptau_by_molecule['rayleigh'] = top_fH2 * top_rho * sigma
    badtau = np.where(~np.isfinite(toptau_by_molecule['rayleigh']))
    toptau_by_molecule['rayleigh'][badtau] = 0

    # tau_by_molecule['rayleigh'] = (fH2 * rho * np.array(len(rho) * [sigma]).T).T
    tau_by_molecule['rayleigh'] = (
        fH2 * rho * np.broadcast_to(sigma[:, None], (len(sigma), len(rho)))
    ).T
    badtau = np.where(~np.isfinite(tau_by_molecule['rayleigh']))
    tau_by_molecule['rayleigh'][badtau] = 0

    tau = tau + tau_by_molecule['rayleigh']

    # HAZE ARRAY, ZPRIME VERSUS WAVELENGTH  --------------------------------------
    if hzlib is None:
        slambda0 = 750.0 * 1e-3  # microns
        sray0 = 2.52 * 1e-28 * 1e-4  # m^2/mol
        sigma = sray0 * (wgrid[::-1] / slambda0) ** (hazeslope)

        toptau_by_molecule['haze'] = 10.0**hazescale * sigma

        hazedensity = np.ones(len(z))
        tau_by_molecule['haze'] = (
            10.0**hazescale * sigma * np.array([hazedensity]).T
        )
        tau = tau + tau_by_molecule['haze']

    else:
        # WEST ET AL. 2004
        sigma = (
            0.0083
            * (wgrid[::-1]) ** (hazeslope)
            * (
                1e0
                + 0.014 * (wgrid[::-1]) ** (hazeslope / 2e0)
                + 0.00027 * (wgrid[::-1]) ** (hazeslope)
            )
        )
        if hazeprof in ['MAX', 'MEDIAN', 'AVERAGE']:
            frh = hzlib['PROFILE'][0][hazeprof][0]
            rh = frh(pressure)
            rh[rh < 0] = 0.0
            haze_ref_pressure = float(pressure[rh == np.max(rh)].item())
            if hazeloc is None:
                hazeshift = 0e0
            else:
                hazeshift = hazeloc - np.log10(haze_ref_pressure)
            splp = np.log10(pressure[::-1])
            splrh = rh[::-1]
            thisfrh = itp(
                splp, splrh, kind='linear', bounds_error=False, fill_value=0e0
            )
            hazewdist = hazeloc - np.log10(pressure)

            if hazethick > 0:
                preval = hazeloc - hazewdist / hazethick - hazeshift
                rh = thisfrh(preval)
                rh[rh < 0] = 0e0
            else:
                rh = thisfrh(np.log10(pressure)) * 0
            if debug:
                jptprofile = 'J' + hazeprof
                jdata = np.array(hzlib['PROFILE'][0][jptprofile])
                jpres = np.array(hzlib['PROFILE'][0]['PRESSURE'])
                myfig = plt.figure(figsize=(12, 6))
                plt.plot(
                    1e6 * jdata, jpres, color='blue', label='Lavvas et al. 2017'
                )
                plt.axhline(haze_ref_pressure, linestyle='--', color='blue')
                plt.plot(
                    1e6 * rh,
                    pressure,
                    'r',
                    label='Parametrized density profile',
                )
                plt.plot(
                    1e6 * thisfrh(np.log10(pressure) - hazeshift),
                    pressure,
                    'g^',
                )
                if hazeloc is not None:
                    plt.axhline(10**hazeloc, linestyle='--', color='red')
                    pass
                plt.semilogy()
                plt.semilogx()
                plt.gca().invert_yaxis()
                plt.xlim([1e-4, np.max(1e6 * rh)])
                plt.tick_params(axis='both', labelsize=20)
                plt.xlabel('Aerosol Density [$n.{cm}^{-3}$]', fontsize=24)
                plt.ylabel('Pressure [bar]', fontsize=24)
                plt.title('Aerosol density profile', fontsize=24)
                plt.legend(
                    loc='center left',
                    frameon=False,
                    fontsize=24,
                    bbox_to_anchor=(1, 1),
                )
                myfig.tight_layout()
                plt.show()
                pass
            pass
        else:
            rh = np.array(
                [np.nanmean(hzlib['PROFILE'][0]['CONSTANT'])] * len(z)
            )
            negrh = rh < 0e0
            if True in negrh:
                rh[negrh] = 0e0
            pass

        top_rh = rh[-1]
        toptau_by_molecule['haze'] = 10.0**hazescale * sigma * top_rh

        hazecontribution = 10.0**hazescale * sigma * np.array([rh]).T
        tau_by_molecule['haze'] = hazecontribution
        tau = tau + tau_by_molecule['haze']
        pass

    # tau (Nzones, N_waves)
    tau = 2e0 * np.asmatrix(dlarray) * np.asmatrix(tau)

    molecules = tau_by_molecule.keys()
    if break_down_by_molecule:
        for molecule in molecules:
            tau_by_molecule[molecule] = (
                2e0
                * np.asmatrix(dlarray)
                * np.asmatrix(tau_by_molecule[molecule])
            )
            pass
        pass

    # include the upper boundary condition on atmosphere here, after line integral
    #  use an analytic estimate for the integrated depth
    # (toptau.. is already defined above as rho*sigma at top of atmosphere)

    if improvedBoundaryCondition:
        scaleHeightsDown = np.log(pressure / pressure[-1])
        experfEquation = np.exp(scaleHeightsDown) * (
            1 - scipyspecial.erf(np.sqrt(scaleHeightsDown))
        )
        # BCintegral = np.sqrt(2 * np.pi * Hestimate * (Rtop + z)) * experfEquation
        BCintegral = np.sqrt(2 * np.pi * Hestimate * (rp0 + z)) * experfEquation

        # ok careful with array broadcasting here
        # toptau is a wavelength array (len 103)
        # BCintegral is a height array (len 100)
        # print('BCintegral', BCintegral)
        # print('BCintegral shape', BCintegral.shape)
        BCintegral = BCintegral[:, np.newaxis]
        # print('BCintegral shape', BCintegral.shape)

        # print('scaleHdown', scaleHeightsDown)
        # print('experfeq', experfEquation)
        # exit()

        for molecule in molecules:
            # print('  starting molecule=', molecule)
            # print('toptau', toptau_by_molecule[molecule])
            # print('tau shape', tau_by_molecule[molecule].shape) #100x103
            # print('tau shape', tau_by_molecule[molecule][-1].shape) #103
            # print('toptau shape', toptau_by_molecule[molecule].shape) #103

            if molecule in toptau_by_molecule:
                # fractionalChange = (
                #    toptau_by_molecule[molecule][np.newaxis, :]
                #    * BCintegral
                #    / (tau_by_molecule[molecule] + 1.0e-30)
                # )
                # hmm these are all the exact same (at same height). strange...
                # print('fractional change', fractionalChange[40,:])
                # this prints a range of heights (fixed wavelengths)
                # print('fractional change', fractionalChange[:,40])
                # check the H=10,lambda=3 case
                # print(
                #    'fractional change',
                #    molecule,
                #    fractionalChange[48, 48],
                #    np.min(fractionalChange),
                #    np.max(fractionalChange),
                # )

                tau_by_molecule[molecule] += (
                    toptau_by_molecule[molecule][np.newaxis, :] * BCintegral
                )
                tau += toptau_by_molecule[molecule][np.newaxis, :] * BCintegral
            else:
                log.warning(
                    '--< molecule missing from atmos B.C.: %s >--', molecule
                )
    if extendedBoundaryCondition:
        for molecule in molecules:
            if molecule in analytictau_by_molecule:
                # print('shape check vs analytic', molecule,
                #      tau_by_molecule[molecule].shape,
                #      analytictau_by_molecule[molecule].shape)
                # print('check vs analytic', molecule,
                #      analytictau_by_molecule[molecule] /
                #      tau_by_molecule[molecule])
                # pick a single wavelength and see how diff varies with height
                # print(
                #    'check vs analytic',
                #    molecule,
                #    analytictau_by_molecule[molecule][:, 57]
                #    / tau_by_molecule[molecule][:, 57],
                # )

                # replace the upper half with the analytic part. see how it looks
                # (and adjust the overall tau accordingly)
                tau[50:, :] -= tau_by_molecule[molecule][50:, :]
                tau[50:, :] += analytictau_by_molecule[molecule][50:, :]
                tau_by_molecule[molecule][50:, :] = analytictau_by_molecule[
                    molecule
                ][50:, :]

    if debug:
        plt.figure(figsize=(12, 6))
        plt.imshow(
            np.log10(tau),
            aspect='auto',
            origin='lower',
            extent=[
                max(wgrid),
                min(wgrid),
                np.log10(max(pressure)),
                np.log10(min(pressure)),
            ],
        )
        plt.ylabel('log10(Pressure)', fontsize=24)
        plt.xlabel('Wavelength [$\\mu m$]', fontsize=24)
        plt.gca().invert_xaxis()
        plt.title('log10(Optical Depth)', fontsize=24)
        plt.tick_params(axis='both', labelsize=20)
        cbar = plt.colorbar()
        cbar.ax.tick_params(labelsize=20)
        # plt.savefig('opticalDepth1.png')  # permission denied
        # plt.savefig('/proj/sdp/bryden/opticalDepth2.png')  # no such file/dir
        # hey this works! but no way to see it.
        #  also it seems to raise bandit security error in pylint
        # plt.savefig('/tmp/opticalDepth3.png')
        # plt.savefig('/home/bryden/opticalDepth4.png') # no such file/dir
        plt.show()
        pass
    return tau, tau_by_molecule, 1e4 / lsig


# --------- ----------------------------------------------------------
# -- ATTENUATION COEFFICIENT -- --------------------------------------
def absorb(
    xsecs,
    qtgrid,
    T,
    # pressure,
    # mmr,
    wgrid,
    iso=0,
    Tref=296.0,
    debug=False,
):
    '''
    G. ROUDIER: HITRAN HITEMP database parser
    '''

    select = np.array(xsecs['Iraw']) == (iso + 1)
    select = np.array(xsecs['Iraw']) == iso + 1
    S = np.array(xsecs['S'])[select]
    E = np.array(xsecs['Epp'])[select]
    nu = np.array(xsecs['nuraw'])[select]
    # these are no longer used (part of removed line shifting,broadening)
    # gself = np.array(xsecs['g_self'])[select]
    # delta = np.array(xsecs['delta'])[select]
    # eta = np.array(xsecs['eta'])[select]
    # gair = np.array(xsecs['g_air'])[select]

    Qref = float(qtgrid['SPL'][iso](Tref))
    try:
        Q = float(qtgrid['SPL'][iso](T))
    except ValueError:
        Q = np.nan
        pass
    c2 = 1e2 * cst.h * cst.c / cst.Boltzmann
    tips = (Qref * np.exp(-c2 * E / T) * (1.0 - np.exp(-c2 * nu / T))) / (
        Q * np.exp(-c2 * E / Tref) * (1.0 - np.exp(-c2 * nu / Tref))
    )
    if np.all(~np.isfinite(tips)):
        tips = 0
    sigma = S * tips
    # gamma is no longer used (was part of removed line broadening)
    # ps = mmr * pressure
    # gamma = np.array(
    #    np.asmatrix(pressure - ps).T * np.asmatrix(gair * (Tref / T) ** eta)
    #    + np.asmatrix(ps).T * np.asmatrix(gself)
    # )
    matnu = np.array(nu)
    absgrid = []
    nugrid = (1e4 / wgrid)[::-1]
    dwnu = np.concatenate((np.array([np.diff(nugrid)[0]]), np.diff(nugrid)))
    binsigma = []
    for nubin, dw in zip(nugrid, dwnu):
        select = (matnu > (nubin - dw / 2.0)) & (matnu <= nubin + dw / 2.0)
        binsigma.append(np.sum(sigma[select]))
        pass
    binsigma = np.array(binsigma) / dwnu
    absgrid.append(binsigma)
    if debug:
        plt.semilogy(1e4 / matnu.T, sigma, '.')
        plt.semilogy(wgrid[::-1], binsigma, 'o')
        plt.xlabel('Wavelength $\\lambda$[$\\mu m$]')
        plt.ylabel('Absorption Coeff [$cm^{2}.molecule^{-1}$]')
        plt.show()
        pass
    return absgrid, nugrid


# --------------------------------------------------------------------
# -- ATOMS ----------------------------------------------------------
def getatomxs(temp, pressure, wgrid, interpolator):

    Nzones = len(pressure)

    T = np.repeat(temp, len(wgrid))
    P = np.repeat(pressure, len(wgrid))
    wl = np.tile(wgrid, Nzones)
    points = np.column_stack((T, P, wl))

    # xsec computation
    sigma = interpolator(points)
    sigma = np.reshape(sigma, (Nzones, len(wgrid)))  # cm^2/mol
    sigma = sigma[:, ::-1].T

    sigma = sigma * 1e-4  # m^2/mol
    lsig = 1e4 / wgrid[::-1]

    return sigma, lsig


# --------------------------------------------------------------------
# -- EXOMOL ----------------------------------------------------------
def getxmolxs(temperaturesAndMaybePressures, xsecs, hiresXSlib=False):
    '''
    G. ROUDIER: Wrapper around EXOMOL Cerberus library
    Also used to read HITRAN data (saved by myxsecs in same format as XOMOL)
    Note that some xslib interpolator are 2-D : both T and P dependence included
    So for hires EXOMOL data (and atomic species) the input values are T,P
    '''
    if hiresXSlib:
        if 'SPLhires2d' in xsecs:
            sigma = xsecs['SPLhires2d'](temperaturesAndMaybePressures)
        else:
            Nwaves = len(xsecs['SPLhires'])
            Natmoslevels = len(temperaturesAndMaybePressures)
            sigma = np.empty((Nwaves, Natmoslevels), dtype=np.float64)
            for i, thisspl in enumerate(xsecs['SPLhires']):
                sigma[i] = thisspl(temperaturesAndMaybePressures)
        nu = np.array(xsecs['SPLNUhires'])
    else:
        sigma = np.array(
            [thisspl(temperaturesAndMaybePressures) for thisspl in xsecs['SPL']]
        )
        nu = np.array(xsecs['SPLNU'])

        # sorting by wavelength should already be done inside of xsec
        # (can cause problems for new method above, with nu under the hood)
        select = np.argsort(nu)
        nu = nu[select]
        sigma = sigma[select]
        pass

    return sigma, nu


# ------------------------- ------------------------------------------
# -- CIA -- ----------------------------------------------------------
def getciaxs(temperatures, xsecs, hiresXSlib=False):
    '''
    G. ROUDIER: Wrapper around CIA Cerberus library
    '''
    if hiresXSlib:
        if 'SPLhires2d' in xsecs:
            sigma = xsecs['SPLhires2d'](temperatures)
        else:
            sigma = np.array(
                [thisspl(temperatures) for thisspl in xsecs['SPLhires']]
            )
        nu = np.array(xsecs['SPLNUhires'])
    else:
        sigma = np.array([thisspl(temperatures) for thisspl in xsecs['SPL']])
        nu = np.array(xsecs['SPLNU'])
        select = np.argsort(nu)
        nu = nu[select]
        sigma = sigma[select]
    return sigma, nu


# -------------------------- -----------------------------------------
# -- PYMC DETERMINISTIC FUNCTIONS -- ---------------------------------
def cloudyfmcerberus(*crbinputs):
    '''
    G. ROUDIER: Wrapper around Cerberus forward model, spherical shell symmetry
    '''
    if 'T' in ctxt.fixedParams:
        tpr = ctxt.fixedParams['T']
        if 'CTP' in ctxt.fixedParams:
            ctp = ctxt.fixedParams['CTP']
            hazescale, hazeloc, hazethick, mdp = crbinputs
        elif 'HScale' in ctxt.fixedParams:
            hazescale = ctxt.fixedParams['HScale']
            hazeloc = ctxt.fixedParams['HLoc']
            hazethick = ctxt.fixedParams['HThick']
            ctp, mdp = crbinputs
        else:
            ctp, hazescale, hazeloc, hazethick, mdp = crbinputs
    else:
        if 'CTP' in ctxt.fixedParams:
            ctp = ctxt.fixedParams['CTP']
            hazescale, hazeloc, hazethick, tpr, mdp = crbinputs
        elif 'HScale' in ctxt.fixedParams:
            hazescale = ctxt.fixedParams['HScale']
            hazeloc = ctxt.fixedParams['HLoc']
            hazethick = ctxt.fixedParams['HThick']
            ctp, tpr, mdp = crbinputs
        else:
            ctp, hazescale, hazeloc, hazethick, tpr, mdp = crbinputs

    # this extra list[] is needed for the single param case (only metallicity)
    if not isinstance(mdp, list):
        mdp = [mdp]

    fmc = np.zeros(ctxt.tspectrum.size)
    if ctxt.model in ['TEC', 'TEA']:
        tceqdict = {}
        mdpindex = 0

        if 'XtoH' in ctxt.fixedParams:
            tceqdict['XtoH'] = ctxt.fixedParams['XtoH']
        else:
            tceqdict['XtoH'] = mdp[mdpindex]
            mdpindex += 1

        if 'CtoO' in ctxt.fixedParams:
            tceqdict['CtoO'] = ctxt.fixedParams['CtoO']
        else:
            tceqdict['CtoO'] = mdp[mdpindex]
            mdpindex += 1
        if 'NtoO' in ctxt.fixedParams:
            tceqdict['NtoO'] = ctxt.fixedParams['NtoO']
        else:
            tceqdict['NtoO'] = mdp[mdpindex]
            mdpindex += 1
        if 'StoO' in ctxt.fixedParams:
            tceqdict['StoO'] = ctxt.fixedParams['StoO']
        else:
            tceqdict['StoO'] = mdp[mdpindex]
            mdpindex += 1
        # print(' XtoH,CtoO,NtoO,StoO =',
        #   tceqdict['XtoH'],tceqdict['CtoO'],tceqdict['NtoO'],tceqdict['StoO'])
        fmc = crbFM().crbmodel(
            tpr,
            ctp,
            hazescale=hazescale,
            hazeloc=hazeloc,
            hazethick=hazethick,
            cheq=tceqdict,
        )
    else:
        mixratio = {}
        for index, key in enumerate(ctxt.modparlbl[ctxt.model]):
            mixratio[key] = mdp[index]

        fmc = crbFM().crbmodel(
            tpr,
            ctp,
            hazescale=hazescale,
            hazeloc=hazeloc,
            hazethick=hazethick,
            mixratio=mixratio,
        )
    fmc = fmc.spectrum
    fmc = fmc[ctxt.cleanup]

    if len(ctxt.mcmcsig) > 0:
        fmc += np.average(ctxt.mcmcdat - fmc, weights=1 / ctxt.mcmcsig**2)

    return fmc


def clearfmcerberus(*crbinputs):
    '''
    Wrapper around Cerberus forward model - NO CLOUDS!
    (Note that this is not actually a cloud-free model; it is a fixed-cloud model!!)
    '''
    # these fixed values are probably set in ariel/core, e.g. -10 for hazescale
    ctp = ctxt.fixedParams['CTP']
    hazescale = ctxt.fixedParams['HScale']
    hazeloc = ctxt.fixedParams['HLoc']
    hazethick = ctxt.fixedParams['HThick']
    # print(' fixed cloud parameters (clear):',ctp,hazescale,hazeloc,hazethick)

    if 'T' in ctxt.fixedParams:
        tpr = ctxt.fixedParams['T']
        mdp = crbinputs[0]
        # this extra list[] is needed for the single param case (only metallicity)
    else:
        tpr, mdp = crbinputs
    # print('clearfmcerberus TPR = ', tpr)
    if not isinstance(mdp, list):
        mdp = [mdp]
    # print(' param values inside of forward model', tpr, mdp)

    fmc = np.zeros(ctxt.tspectrum.size)
    if ctxt.model in ['TEC', 'TEA']:
        tceqdict = {}
        mdpindex = 0
        if 'XtoH' in ctxt.fixedParams:
            tceqdict['XtoH'] = ctxt.fixedParams['XtoH']
        else:
            tceqdict['XtoH'] = mdp[mdpindex]
            mdpindex += 1

        if 'CtoO' in ctxt.fixedParams:
            tceqdict['CtoO'] = ctxt.fixedParams['CtoO']
        else:
            tceqdict['CtoO'] = mdp[mdpindex]
            mdpindex += 1
        if 'NtoO' in ctxt.fixedParams:
            tceqdict['NtoO'] = ctxt.fixedParams['NtoO']
        else:
            tceqdict['NtoO'] = mdp[mdpindex]
            mdpindex += 1
        if 'StoO' in ctxt.fixedParams:
            tceqdict['StoO'] = ctxt.fixedParams['StoO']
        else:
            tceqdict['StoO'] = mdp[mdpindex]
            mdpindex += 1
        # print(' XtoH,CtoO,NtoO,StoO =',
        #   tceqdict['XtoH'],tceqdict['CtoO'],tceqdict['NtoO'],tceqdict['StoO'])

        # print('calculating forward model XtoH =', tceqdict['XtoH'])

        fmc = crbFM().crbmodel(
            tpr,
            float(ctp),
            hazescale=float(hazescale),
            hazeloc=float(hazeloc),
            hazethick=float(hazethick),
            cheq=tceqdict,
        )
    else:
        mixratio = {}
        for index, key in enumerate(ctxt.modparlbl[ctxt.model]):
            mixratio[key] = mdp[index]
            pass
        fmc = crbFM().crbmodel(
            tpr,
            float(ctp),
            hazescale=float(hazescale),
            hazeloc=float(hazeloc),
            hazethick=float(hazethick),
            mixratio=mixratio,
        )
    fmc = fmc.spectrum
    fmc = fmc[ctxt.cleanup]

    # (no need for isfinite check; that's what cleanup does already)
    # if np.all(np.isfinite(ctxt.mcmcdat)):
    fmc += np.average(ctxt.mcmcdat - fmc, weights=1 / ctxt.mcmcsig**2)
    # else:
    #     fmc += np.nanmean(ctxt.mcmcdat - fmc)

    return fmc


def crbnrs(*nodes):
    '''
    GMR: JWST NRS FORWARD MODEL
    '''
    nms = list(ctxt.priors)
    if 'T' in nms:
        temperature = nodes[nms.index('T')]
        pass
    else:  # Change that for general case
        temperature = 1000
        pass
    if 'CTP' in nms:
        cloudtop = nodes[nms.index('CTP')]
        pass
    else:
        cloudtop = 1.0
        pass
    offset = nodes[nms.index('NRS2-NRS1')]
    cheq = None
    mixratio = None
    dctprm = {}
    for p in ctxt.modparlbl[ctxt.model]:
        dctprm[p] = nodes[nms.index(p)]
        pass
    if ctxt.model in ['TEA', 'CEA']:
        cheq = dctprm
        fk = [k for k in ['XtoH', 'CtoO', 'NtoO', 'StoO'] if k not in cheq]
        for k in fk:
            cheq[k] = 0.0
            pass
        pass
    if ctxt.model in ['FREE']:
        mixratio = dctprm
        pass
    # if 'HIRES' in ctxt.model:
    #    hiresXSlib=True
    # else:
    # hiresXSlib=False
    #    pass
    out = (
        crbFM()
        .crbmodel(
            temperature,
            cloudtop,
            cheq=cheq,
            mixratio=mixratio,
            hazescale=ctxt.fixedParams['HScale'],
            hazethick=ctxt.fixedParams['HThick'],
            hazeloc=ctxt.fixedParams['HLoc'],
            chemistry=ctxt.model,
            planet=ctxt.planet,
            rp0=ctxt.rp0,
            orbp=ctxt.orbp,
            wgrid=ctxt.mcmcwav,
            xsecs=ctxt.xsl['XSECS'],
            hitemplist=ctxt.runtime[
                'cerberus_crbmodel_HITEMPmolecules'
            ].molecules,
            cialist=ctxt.runtime['cerberus_crbmodel_HITRANmolecules'].molecules,
            xmollist=ctxt.runtime[
                'cerberus_crbmodel_EXOMOLmolecules'
            ].molecules,
            nlevels=ctxt.runtime['cerberus_crbmodel_nlevels'].value(),
            Hsmax=ctxt.runtime['cerberus_crbmodel_Hsmax'].value(),
            solrad=ctxt.runtime['cerberus_crbmodel_solrad'].value(),
            tea_data=ctxt.interp_tea,
            # hiresXSlib=hiresXSlib,
            improvedBoundaryCondition=True,
        )
        .spectrum
    )
    select = ctxt.mcmcwav > ctxt.offsetthr
    out[select] = out[select] - (offset * 1e-6)

    return out
