'''Transit Database Products View'''

# Heritage code shame:
# pylint: disable=invalid-name,duplicate-code
# pylint: disable=too-many-arguments,too-many-branches,too-many-locals,too-many-nested-blocks,too-many-positional-arguments,too-many-statements

# -- IMPORTS -- ------------------------------------------------------

import dawgie
import logging
import corner

import excalibur
from excalibur.transit.core import (
    composite_spectrum,
    bin_spectrum,
)
import excalibur.util.bokorner as corner
from excalibur.util.plotters import (
    save_bokeh_toscreen,
    save_plot_toscreen,
    plot_normalized_byvisit,
    add_scale_height_labels,
    outlier_aware_hist,
)
from excalibur.util.svs import ExcaliburSV

from bokeh.layouts import column
from bokeh.models import ColumnDataSource, Whisker
from bokeh.palettes import Category10
from bokeh.plotting import figure, show

import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import cauchy, norm, t
from scipy.interpolate import interp1d

log = logging.getLogger(__name__)


# ------------- ------------------------------------------------------
# -- SV -- -----------------------------------------------------------
class NormSV(ExcaliburSV):
    '''transit.normalization view'''

    def __init__(self, name):
        '''__init__ ds'''
        ExcaliburSV.__init__(self, name, dawgie.VERSION(1, 1, 1))

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''view ds'''
        if self['STATUS'][-1]:
            for p in self['data']:
                visitor.add_declaration('PLANET: ' + p)
                if 'HST' in self.name():
                    if 'vignore' in self['data'][p]:
                        for v, m in zip(
                            self['data'][p]['vignore'], self['data'][p]['trial']
                        ):
                            strignore = str(int(v)) + '  ' + m
                            visitor.add_declaration('VISIT: ' + strignore)
                            pass
                        pass
                    if 'plot_normalized_byvisit' in self['data'][p].keys():
                        for index, v in enumerate(self['data'][p]['visits']):
                            textlabel = (
                                '--------- Visit: ' + str(v) + ' ---------'
                            )
                            if index >= len(
                                self['data'][p]['plot_normalized_byvisit']
                            ):
                                # this is an error!  should be a plot for each visit!
                                pass
                            else:
                                visitor.add_image(
                                    '...',
                                    textlabel,
                                    self['data'][p]['plot_normalized_byvisit'][
                                        index
                                    ],
                                )
                                pass
                            pass
                        pass
                    # keep on-the-fly plotting, so that older RUNIDs still work
                    elif 'vrange' in self['data'][p]:
                        vrange = self['data'][p]['vrange']
                        plot_normalized_byvisit(
                            self['data'][p], vrange, visitor
                        )
                        pass
                    pass
                if 'JWST' in self.name():
                    for det in self['data'][p]['nspec']:
                        for v in self['data'][p]['nspec'][det]:
                            viewdata = self['data'][p]['nspec'][det][v]
                            fig = plt.figure(figsize=(12, 9))
                            plt.imshow(
                                viewdata.T, interpolation='none', aspect='auto'
                            )
                            plt.clim(0.99, 1.01)
                            cbar = plt.colorbar()
                            cbar.ax.tick_params(labelsize=18)
                            plt.tick_params(labelsize=18)
                            save_plot_toscreen(fig, visitor)
                            fig = None
                            pass
                        pass
                    pass
                pass
            pass
        pass

    pass


class WhiteLightSV(ExcaliburSV):
    '''transit.whitelight view'''

    def __init__(self, name):
        '''__init__ ds'''
        ExcaliburSV.__init__(self, name, dawgie.VERSION(1, 1, 3))

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''view ds'''
        if self['STATUS'][-1]:
            if 'HST' in self.name():
                mergesv = bool(self.name() == 'HST')
                for p in self['data'].keys():
                    # for older RUNIDs there is no saved plot; make it now
                    if 'plot_lc' not in self['data'][p]:
                        visits = self['data'][p]['visits']
                        # phase,allwhite is the data before shifting
                        phase = self['data'][p]['phase']
                        allwhite = self['data'][p]['allwhite']
                        # postphase,allwhite/postim is the data after shifting
                        postphase = self['data'][p]['postphase']
                        postim = self['data'][p]['postim']
                        # phase,postlc is the model
                        postflatphase = np.array(
                            self['data'][p]['postflatphase']
                        )
                        postlc = np.array(self['data'][p]['postlc'])

                        # myfig = plt.figure(figsize=(10, 6))
                        # plt.title('Planet '+p, fontsize=14)
                        myfig, (ax1, ax2) = plt.subplots(
                            2,
                            1,
                            figsize=(9, 7),
                            sharex=True,
                            gridspec_kw={'height_ratios': [3, 1]},
                        )
                        myfig.subplots_adjust(hspace=0.03, right=0.8)
                        ax1.set_title('Planet ' + p, fontsize=16)
                        # ax1.set_xlabel('Orbital Phase', fontsize=14)
                        ax1.set_ylabel(
                            'Normalized Post-Whitelight Curve', fontsize=14
                        )
                        for index, v in enumerate(visits):
                            # plot the normalized/shifted data
                            if mergesv:
                                vlabel = self['data'][p]['allfltrs'][index]
                            else:
                                vlabel = 'visit ' + str(v)
                            ax1.plot(
                                np.array(postphase[index]),
                                np.array(allwhite[index])
                                / np.array(postim[index]),
                                'o',
                                zorder=3,
                                label=vlabel,
                            )

                            # plot the pre-correction data
                            if index == len(visits) - 1:
                                ax1.plot(
                                    np.array(phase[index]),
                                    np.array(allwhite[index]),
                                    'k+',
                                    zorder=2,
                                    label='pre-correction',
                                )
                            else:
                                ax1.plot(
                                    np.array(phase[index]),
                                    np.array(allwhite[index]),
                                    'k+',
                                    zorder=2,
                                )

                            # add a lower panel showing the data-model residuals
                            model_interpolator = interp1d(
                                postflatphase[np.argsort(postflatphase)],
                                postlc[np.argsort(postflatphase)],
                                kind='linear',
                                fill_value='extrapolate',
                            )
                            model_at_observed_time = model_interpolator(
                                np.array(postphase[index])
                            )
                            residuals = (
                                np.array(allwhite[index])
                                / np.array(postim[index])
                                - model_at_observed_time
                            )

                            ax2.plot(
                                np.array(postphase[index]),
                                residuals,
                                'o',
                                color='black',
                                markerfacecolor='None',
                            )
                            ax2.axhline(
                                y=0,
                                color='black',
                                linestyle='dashed',
                                linewidth=1,
                            )
                            ax2.set_xlabel('Orbital Phase', fontsize=14)
                            ax2.set_ylabel('Residuals', fontsize=14)

                        xdatarange = ax1.get_xlim()
                        # use full model (not just at some points) if available
                        if 'modellc' in self['data'][p].keys():
                            modelphase = np.array(self['data'][p]['modelphase'])
                            modellc = np.array(self['data'][p]['modellc'])
                            # the points are ordered by time, not by phase
                            #  so sorting is needed for multi-visit observations
                            # otherwise you get weird wrap-around in the line plots
                            ax1.plot(
                                modelphase[np.argsort(modelphase)],
                                modellc[np.argsort(modelphase)],
                                '-',
                                c='k',
                                marker='None',
                                zorder=1,
                                label='model',
                            )
                            # model phases only go from -0.5 to 0.5 (not good for eclipse)
                            # plot the model line a second time,
                            # but shifting the phases over by 1
                            ax1.plot(
                                modelphase[np.argsort(modelphase)] + 1,
                                modellc[np.argsort(modelphase)],
                                '-',
                                c='k',
                                marker='None',
                                zorder=1,
                            )
                        else:
                            ax1.plot(
                                postflatphase,
                                postlc,
                                '^',
                                zorder=1,
                                label='model',
                            )
                            # '^', c='green', zorder=1, label='model')
                        ax1.set_xlim(xdatarange)

                        if len(visits) > 14:
                            ncol = 2
                        else:
                            ncol = 1
                        if mergesv:
                            ax1.legend(
                                loc='best',
                                ncol=ncol,
                                mode='expand',
                                numpoints=1,
                                borderaxespad=0.0,
                                frameon=False,
                            )
                            # myfig.tight_layout()
                        else:
                            ax1.legend(
                                bbox_to_anchor=(1 + 0.1 * (ncol - 0.5), 0.5),
                                loc=5,
                                ncol=ncol,
                                mode='expand',
                                numpoints=1,
                                borderaxespad=0.0,
                                frameon=False,
                            )
                            # myfig.tight_layout(rect=[0,0,(1 - 0.1*ncol),1])

                        save_plot_toscreen(myfig, visitor)

                    # include whitelight corner plot for this planet, if available
                    #  (this actually shows all saved SVs that start with 'plot')
                    for savedresult in self['data'][p].keys():
                        if 'plot' in savedresult:
                            textlabel = 'Planet ' + p
                            visitor.add_image(
                                '...',
                                textlabel,
                                self['data'][p][savedresult],
                            )
                            pass
                        pass
                    pass
                pass
            elif 'Spitzer' in self.name():
                # for each planet
                for p in self['data'].keys():
                    # for each event
                    for i in range(len(self['data'][p])):
                        # plots are saved into sv
                        visitor.add_image(
                            '...', ' ', self['data'][p][i]['plot_bestfit']
                        )
                        visitor.add_image(
                            '...', ' ', self['data'][p][i]['plot_residual_fft']
                        )
                        visitor.add_image(
                            '...', ' ', self['data'][p][i]['plot_posterior']
                        )
                        visitor.add_image(
                            '...', ' ', self['data'][p][i]['plot_pixelmap']
                        )
                        pass
                    pass
                pass
            # >-- Sophia GRUSNIS: JWST
            elif 'JWST' in self.name():
                for pln in self['data']:
                    for dtc in self['data'][pln]:
                        for vst in [
                            t
                            for t in self['data'][pln][dtc]
                            if t in str(np.arange(100))
                        ]:
                            dat = self['data'][pln][dtc][vst]
                            tms = np.array(dat['prewhite_time'])
                            trd = np.argsort(tms)
                            select = abs(np.array(dat['prewhite_sep'])[trd]) < 2

                            x = tms[trd][select]
                            y_pw = np.array(dat['prewhite'])[trd][select]
                            y_err = np.array(dat['prewhite_err'])[trd][select]
                            y_flat = np.array(dat['flatwht'])[trd][select]
                            y_mod = np.array(dat['lcmodel'])[trd][select]

                            source = ColumnDataSource(
                                data=dict(
                                    x=x,
                                    y_pw=y_pw,
                                    upper=y_pw + y_err,
                                    lower=y_pw - y_err,
                                    y_flat=y_flat,
                                    y_mod=y_mod,
                                    resid=y_flat - y_mod,
                                    zero=np.zeros_like(x),
                                    err_1u=y_err,
                                    err_1l=-y_err,
                                    err_2u=2.0 * y_err,
                                    err_2l=-2.0 * y_err,
                                )
                            )

                            # Top subplot (equivalent to axs[0], 12x4.5 inches -> ~1200x450 px)
                            p0 = figure(
                                width=1200,
                                height=450,
                                title=' '.join([pln, dtc, vst]),
                                tools='save',
                                toolbar_location='right',
                            )
                            p0.title.text_font_size = '20pt'
                            p0.yaxis.axis_label = 'Flux [F_*]'
                            p0.yaxis.axis_label_text_font_size = '20pt'
                            p0.yaxis.major_label_text_font_size = '18pt'
                            p0.xaxis.visible = False  # Shared x-axis with hspace=0
                            
                            # Gray errorbar + line + circles
                            p0.line(
                                'x', 'y_pw', source=source, color='gray', line_alpha=0.2
                            )
                            p0.scatter(
                                'x',
                                'y_pw',
                                source=source,
                                marker='circle',
                                color='gray',
                                alpha=0.2,
                                size=6,
                            )
                            p0.add_layout(
                                Whisker(
                                    source=source,
                                    base='x',
                                    upper='upper',
                                    lower='lower',
                                    line_color='gray',
                                    line_alpha=0.2,
                                    upper_head=None,
                                    lower_head=None,
                                )
                            )

                            # Blue circles & red dashed model
                            p0.scatter(
                                'x',
                                'y_flat',
                                source=source,
                                marker='circle',
                                color='blue',
                                alpha=0.5,
                                size=6,
                            )
                            p0.line(
                                'x',
                                'y_mod',
                                source=source,
                                color='red',
                                line_dash='dashed',
                            )

                            # Bottom subplot (equivalent to axs[1], shared x_range)
                            p1 = figure(
                                width=1200,
                                height=450,
                                x_range=p0.x_range,
                                tools='save',
                                toolbar_location='right',
                            )
                            p1.xaxis.axis_label = 'Time [JD]'
                            p1.xaxis.axis_label_text_font_size = '20pt'
                            p1.xaxis.major_label_text_font_size = '18pt'
                            p1.yaxis.major_label_text_font_size = '18pt'

                            # Shaded 1-sigma and 2-sigma regions
                            p1.varea(
                                x='x',
                                y1='err_1l',
                                y2='err_1u',
                                source=source,
                                fill_color='gray',
                                fill_alpha=0.2,
                            )
                            p1.varea(
                                x='x',
                                y1='err_2l',
                                y2='err_2u',
                                source=source,
                                fill_color='gray',
                                fill_alpha=0.2,
                            )

                            # Zero baseline & blue residual points
                            p1.line(
                                'x', 'zero', source=source, line_dash='dashed'
                            )
                            p1.scatter(
                                'x',
                                'resid',
                                source=source,
                                marker='circle',
                                color='blue',
                                alpha=0.5,
                                size=6,
                            )
                            
                            fig = column(p0, p1)
                            save_bokeh_toscreen(fig, visitor)
                            fig = None
                            
                            # Corner plot (already Bokeh via bokorner)
                            mclbl = list(dat['mctrace'])
                            mcarr = np.array([dat['mctrace'][k] for k in dat['mctrace']])
                            fig = corner.corner(
                                mcarr.T,
                                quantiles=[0.16, 0.5, 0.84],
                                levels=(
                                    0.393,
                                    0.675,
                                ),
                                labels=mclbl,
                                #label_kwargs={'fontsize': 20},
                            )
                            save_bokeh_toscreen(fig, visitor)
                            fig = None
                            pass
                        pass
                    pass
                pass
            # JWST >--
            pass
        pass

    pass


class SpectrumSV(ExcaliburSV):
    '''transit.spectrum view'''

    def __init__(self, name):
        '''__init__ ds'''
        ExcaliburSV.__init__(self, name, dawgie.VERSION(1, 1, 0))

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''view ds'''
        if self['STATUS'][-1]:
            if self.name() == "Composite":
                plist = []
                for f in self['data'].keys():
                    if self['data'][f]['data'].keys():
                        plist.extend(list(self['data'][f]['data'].keys()))
                for p in plist:
                    try:
                        fig = composite_spectrum(
                            self['data'], 'Composite Spectrum', p
                        )
                        save_plot_toscreen(fig, visitor)
                    except KeyError:
                        pass
                    pass
                pass
            elif 'HST' in self.name():
                for p in self['data'].keys():
                    visitor.add_declaration('PLANET: ' + p)
                    if 'Teq' in self['data'][p]:
                        Teq = str(int(self['data'][p]['Teq']))
                        pass
                    else:
                        Teq = ''
                    vspectrum = np.array(self['data'][p]['ES'])
                    specerr = np.array(self['data'][p]['ESerr'])
                    specwave = np.array(self['data'][p]['WB'])
                    specerr = abs(vspectrum**2 - (vspectrum + specerr) ** 2)
                    vspectrum = vspectrum**2

                    myfig, ax = plt.subplots(figsize=(8, 6))
                    plt.title(p + ' ' + Teq)
                    ax.errorbar(
                        specwave,
                        1e2 * vspectrum,
                        fmt='.',
                        yerr=1e2 * specerr,
                        color='lightgray',
                    )
                    waveb, specb, errb = bin_spectrum(
                        specwave, vspectrum, specerr
                    )
                    ax.errorbar(
                        waveb,
                        1e2 * specb,
                        fmt='^',
                        yerr=1e2 * errb,
                        color='blue',
                    )
                    plt.xlabel(str('Wavelength [$\\mu$m]'))
                    plt.ylabel(str('$(R_p/R_*)^2$ [%]'))
                    add_scale_height_labels(
                        self['data'][p], vspectrum, ax, myfig
                    )
                    save_plot_toscreen(myfig, visitor)
                    # now display unmasked spectrum
                    if 'MCPOST' in self['data'][p]:
                        myfig, ax = plt.subplots(figsize=(8, 6))
                        plt.title('Unmasked Spectrum')
                        plt.xlabel(str('Wavelength [$\\mu$m]'))
                        plt.ylabel(str('$(R_p/R_*)^2$ [%]'))
                        fullspec = [
                            np.mean(mc['rprs']) if np.isnan(rp) else rp
                            for mc, rp in zip(
                                self['data'][p]['MCTRACE'],
                                self['data'][p]['ES'],
                            )
                        ]
                        fullspec = np.array(fullspec)
                        fullspecerr = np.array(self['data'][p]['ESerr'])
                        fullspecwave = np.array(self['data'][p]['WB'])
                        fullspecerr = abs(
                            fullspec**2 - (fullspec + fullspecerr) ** 2
                        )
                        fullspec = fullspec**2
                        ax.errorbar(
                            fullspecwave,
                            1e2 * fullspec,
                            fmt='.',
                            yerr=1e2 * fullspecerr,
                        )
                        # highlight high variance channels
                        if 'LCFIT' in self['data'][p]:
                            spec_rsdpn = [
                                np.nanstd(i['residuals']) / i['dnoise']
                                for i in self['data'][p]['LCFIT']
                            ]
                            mask = upper_outlier_mask(spec_rsdpn)
                            if sum(mask) > 0:
                                ax.errorbar(
                                    fullspecwave[mask],
                                    1e2 * fullspec[mask],
                                    fmt='.',
                                    yerr=1e2 * fullspecerr[mask],
                                    label='High Light Curve Residual',
                                )
                                ax.legend()
                        # show right axis in scale height
                        add_scale_height_labels(
                            self['data'][p], vspectrum, ax, myfig
                        )
                        save_plot_toscreen(myfig, visitor)
                    # now display completion plot
                    if 'Hs' in self['data'][p] and len(vspectrum) > 1:
                        Hs = self['data'][p]['Hs'][0]
                        if Hs > 1:
                            Hs = Hs / (self['data'][p]['RSTAR'][0])
                        rp0hs = np.sqrt(np.nanmedian(vspectrum))
                        if not np.all(np.isnan(vspectrum)):
                            log.warning('the whole spectrum is NaN!')
                        else:
                            rprs_in_Hs = abs(np.sqrt(vspectrum) - rp0hs) / Hs
                            # sort non-nan values
                            sorted_Hs = sorted(
                                [i for i in rprs_in_Hs if not np.isnan(i)]
                            )
                            num_spec = len(sorted_Hs)
                            max_Hs = max(sorted_Hs)
                            # percent wizardry to make stepped graph
                            percent = [
                                (q / num_spec) * 100
                                for i in range(num_spec)
                                for q in [i, i + 1]
                            ]
                            # now duplicate values to make tiered step graph
                            sorted_Hs = [i for i in sorted_Hs for j in [0, 0]]
                            # now ensure completion of graph even if > 5 Hs elements
                            sorted_Hs.append(max_Hs)
                            percent.append(percent[-1])
                        perc_rejected = (
                            len([i for i in vspectrum if np.isnan(i)])
                            / len(vspectrum)
                            * 100
                        )
                        myfig, ax = plt.subplots(figsize=(8, 6))
                        plt.title(
                            f'Cumulative Spectrum Distribution in Hs ({perc_rejected:.1f}% rejected)'
                        )
                        ax.plot(sorted_Hs, percent)
                        ax.axvline(4, 0, c='black')
                        plt.xlabel(str('Absolute Modulation [H$_s$]'))
                        plt.ylabel(str('Percent [%]'))
                        plt.ylim((0, 100))
                        save_plot_toscreen(myfig, visitor)
                    if 'LCFIT' in self['data'][p]:
                        spec_rsdpn = [
                            np.nanstd(i['residuals']) / i['dnoise']
                            for i in self['data'][p]['LCFIT']
                        ]
                        avg_rsdpn = np.nanmean(spec_rsdpn)
                        rsdm_msg = 'RSDM is the standard deviation of the light curve residuals normalized to units of theoretical shot noise.'
                        visitor.add_primitive(
                            f'Average RSDM: {avg_rsdpn} ({rsdm_msg})'
                        )
                        myfig, ax = plt.subplots(figsize=(8, 6))
                        plt.title('RSDM by Wavelength')
                        ax.plot(self['data'][p]['WB'], spec_rsdpn, 'o')
                        plt.xlabel(str('Wavelength [$\\mu$m]'))
                        plt.ylabel(
                            str('Residual Standard Deviation [Shot Noise]')
                        )
                        save_plot_toscreen(myfig, visitor)
                    if 'LCFIT' in self['data'][p]:  # correlated noise analysis
                        residuals = [
                            i['residuals'] for i in self['data'][p]['LCFIT']
                        ]
                        max_depth = 10
                        recursive_resids = merge_mean(residuals, max_depth)
                        x = [2**i for i in range(len(recursive_resids))]
                        resid_std = [
                            np.nanmean([np.nanstd(resids) for resids in row])
                            for row in recursive_resids
                        ]
                        resid_std = np.array(resid_std)
                        relative_expec = [resid_std[0] / np.sqrt(i) for i in x]
                        all_shot = [
                            row['dnoise'] for row in self['data'][p]['LCFIT']
                        ]
                        shot_noise_est = np.mean(all_shot)
                        shot_noise_expec = [
                            shot_noise_est / np.sqrt(i) for i in x
                        ]
                        myfig, ax = plt.subplots(1, 2, figsize=(8, 5))
                        ax[0].set_title('LC Residual SD Behavior')
                        ax[0].set_xlabel('# synthetic channels averaged')
                        ax[0].set_ylabel('Residual Std.')
                        ax[0].plot(x, resid_std, '-o', label='Observed')
                        ax[0].plot(
                            x,
                            relative_expec,
                            c='black',
                            label='Expected (Relative)',
                        )
                        ax[0].plot(
                            x,
                            shot_noise_expec,
                            c='purple',
                            label='Expected (Shot Noise)',
                        )
                        ax[0].set_xscale('log', base=2)
                        ax[0].legend()
                        ax[1].set_title('Observed to Expected SD Ratio')
                        ax[1].set_xlabel('# synthetic channels averaged')
                        ax[1].set_ylabel('Standard Deviation Ratio')
                        ax[1].plot(
                            x,
                            resid_std / np.array(relative_expec),
                            label='Empirical Expected Ratio',
                        )
                        ax[1].plot(
                            x,
                            resid_std / np.array(shot_noise_expec),
                            label='Shot Noise Ratio',
                        )
                        ax[1].set_xscale('log', base=2)
                        ax[1].legend()
                        save_plot_toscreen(myfig, visitor)
                        pass
                    pass
                pass
            # --< JWST
            elif 'JWST' in self.name():
                for pln in self['data']:
                    dtc = list(self['data'][pln])
                    for vst in [
                        t
                        for t in self['data'][pln][dtc[0]]
                        if t in [str(int(i)) for i in np.arange(100)]
                    ]:
                        wave = [self['data'][pln][d][vst]['WB'] for d in dtc]
                        spec = [self['data'][pln][d][vst]['ES'] for d in dtc]
                        err = [self['data'][pln][d][vst]['ESerr'] for d in dtc]
                        res = []
                        for d in dtc:  # GMR: Ugly but necessary see issue #343
                            addme = []
                            for lc, ld in zip(
                                self['data'][pln][d][vst]['LCFIT'],
                                self['data'][pln][d][vst]['LCDATA'],
                            ):
                                addme.append(np.mean(np.abs(lc - ld)))
                                pass
                            res.append(np.array(addme))
                            pass
                        cleanup = [
                            r
                            < (
                                np.percentile(r, 50)
                                + 3.0
                                * np.std(r[r < np.percentile(r, 50 + 68 / 2)])
                            )
                            for r in res
                        ]
                        # 1. Create the top figure (equivalent to axs[0])
                        p0 = figure(
                            width=1200,
                            height=770,  # Proportional to 24/28 of 900px
                            title=" ".join([pln, vst]),
                            tools="save",  # Restricts toolbar strictly to Save to Disk
                        )
                        p0.title.text_font_size = "20pt"
                        p0.xaxis.visible = False  # Hide top x-axis to match hspace=0 & sharex=True

                        # 2. Create the bottom figure (equivalent to axs[1])
                        p1 = figure(
                            width=1200,
                            height=130,  # Proportional to 4/28 of 900px
                            x_range=p0.x_range,  # Links x-axes (sharex=True)
                            tools="",
                        )
                        
                        # Use Bokeh's default color cycle to match Matplotlib's auto-coloring per loop
                        colors = Category10[10]
                        
                        # 3. Plot data across detectors/channels
                        for ndx, _ in enumerate(dtc):
                            color = colors[ndx % len(colors)]
                            mask = cleanup[ndx]
                            
                            # Top subplot data & error bar bounds
                            x_clean = wave[ndx][mask]
                            y_clean = spec[ndx][mask] ** 2
                            y_err = err[ndx][mask] ** 2 + 2.0 * err[ndx][mask] * spec[ndx][mask]
                            
                            source_top = ColumnDataSource(
                                data=dict(
                                    x=x_clean,
                                    y=y_clean,
                                    upper=y_clean + y_err,
                                    lower=y_clean - y_err,
                                )
                            )
                            
                            # Scatter markers ('o', alpha=0.5)
                            p0.scatter(
                                x="x",
                                y="y",
                                source=source_top,
                                marker="circle",
                                size=8,
                                color=color,
                                alpha=0.5,
                            )
                            
                            # Error bars (Whiskers)
                            whisker = Whisker(
                                base="x",
                                upper="upper",
                                lower="lower",
                                source=source_top,
                                line_color=color,
                                line_alpha=0.5,
                                upper_head=None,  # Matplotlib default has no caps unless capsize is set
                                lower_head=None,
                            )
                            p0.add_layout(whisker)
                            
                            # Bottom subplot: all points ('g^', alpha=0.5)
                            p1.scatter(
                                x=wave[ndx],
                                y=res[ndx],
                                marker="triangle",
                                size=8,
                                color="green",
                                alpha=0.5,
                            )
                            
                            # Bottom subplot: rejected points ('rx', ms=10)
                            p1.scatter(
                                x=wave[ndx][~mask],
                                y=res[ndx][~mask],
                                marker="x",
                                size=10,
                                color="red",
                            )
                            
                            # 4. Styling & LaTeX Labels (Bokeh 3+ supports $$...$$ natively)
                            p0.yaxis.axis_label = r"$$(r_p / R_*)^2$$"
                            p0.yaxis.axis_label_text_font_size = "20pt"
                            p0.yaxis.major_label_text_font_size = "18pt"
                            
                            p1.yaxis.axis_label = r"$$\Delta_{LC}$$"
                            p1.yaxis.axis_label_text_font_size = "20pt"
                            p1.yaxis.major_label_text_font_size = "18pt"
                            
                            p1.xaxis.axis_label = r"$$\text{Wavelength } [\mu\text{m}]$$"
                            p1.xaxis.axis_label_text_font_size = "20pt"
                            p1.xaxis.major_label_text_font_size = "18pt"
                            
                            # 5. Stack figures vertically with zero spacing (equivalent to hspace=0)
                            layout = column(p0, p1, spacing=0)
                            
                            # Display or export (replaces save_plot_toscreen)
                            save_bokeh_toscreen(layout, visitor)
                        # Separate photon noise comparison.
                        for ndx, detector_name in enumerate(dtc):
                            visit_data = self['data'][pln][detector_name][vst]
                            if 'PHOTON_DEPTH_ERR' not in visit_data:
                                continue

                            wavelength = np.asarray(visit_data['WB'])
                            radius_ratio = np.asarray(visit_data['ES'])
                            radius_error = np.asarray(visit_data['ESerr'])
                            depth = radius_ratio**2
                            assigned_error = np.abs(
                                (radius_ratio + radius_error) ** 2 - depth
                            )
                            photon_error = np.asarray(
                                visit_data['PHOTON_DEPTH_ERR']
                            )
                            keep = (
                                cleanup[ndx]
                                & np.isfinite(wavelength)
                                & np.isfinite(depth)
                                & np.isfinite(assigned_error)
                                & np.isfinite(photon_error)
                                & (photon_error > 0)
                            )
                            if not np.any(keep):
                                continue

                            fig, ax = plt.subplots(figsize=(10, 6))
                            ax.errorbar(
                                wavelength[keep],
                                depth[keep] * 1e6,
                                yerr=assigned_error[keep] * 1e6,
                                fmt='none',
                                ecolor='red',
                                elinewidth=2,
                                alpha=0.7,
                                label='Pipeline uncertainty',
                            )
                            ax.errorbar(
                                wavelength[keep],
                                depth[keep] * 1e6,
                                yerr=photon_error[keep] * 1e6,
                                fmt='o',
                                markersize=3,
                                color='black',
                                ecolor='black',
                                elinewidth=2,
                                label='Estimated photon noise',
                            )
                            ax.set_title(f'{pln} — {detector_name} visit {vst}')
                            ax.set_xlabel('Wavelength [µm]')
                            ax.set_ylabel('Transit depth [ppm]')
                            ax.legend()
                            fig.tight_layout()
                            save_plot_toscreen(fig, visitor)

                            # Histogram: compare uncertainties across wavelength bins.
                            ratio = assigned_error[keep] / photon_error[keep]
                            ratio = ratio[np.isfinite(ratio)]
                            if not ratio.size:
                                continue
                            ratio_mean = np.mean(ratio)
                            ratio_std = np.std(ratio)

                            fig, ax = plt.subplots(figsize=(10, 6))
                            ax.hist(
                                ratio,
                                bins='auto',
                                color='0.7',
                                edgecolor='black',
                            )
                            ax.axvline(
                                1.0,
                                color='black',
                                linestyle='--',
                            )
                            ax.axvline(
                                ratio_mean,
                                color='red',
                                label=f'Mean = {ratio_mean:.2f}; '
                                f'std dev = {ratio_std:.2f}',
                            )
                            ax.set_title(f'{pln} — {detector_name} visit {vst}')
                            ax.set_xlabel(
                                'Pipeline depth uncertainty / photon uncertainty'
                            )
                            ax.set_ylabel('Number of wavelength bins')
                            ax.legend()
                            fig.tight_layout()
                            save_plot_toscreen(fig, visitor)
                        pass
                    pass
                pass
            # JWST >--
            pass
        pass

    pass


class StarspotSV(ExcaliburSV):
    '''transit.spectrum view'''

    def __init__(self, name):
        '''__init__ ds'''
        ExcaliburSV.__init__(self, name, dawgie.VERSION(1, 1, 0))

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''view ds'''
        if self['STATUS'][-1]:
            for p in self['data'].keys():
                visitor.add_declaration('PLANET: ' + p)
                for savedresult in self['data'][p].keys():
                    # anything with 'plot' in it is a saved .png figure
                    if 'plot' in savedresult:
                        if savedresult.endswith('_spectrum'):
                            plotlabel = 'the data itself'
                        elif savedresult.endswith('_limbCoeffs'):
                            plotlabel = 'assumed limb darkening coefficients'
                        elif savedresult.endswith('_limbdarkening'):
                            plotlabel = 'assumed limb darkening'
                        elif savedresult.endswith('_transitdepths'):
                            plotlabel = (
                                'transit depth for various starspot models'
                            )
                        elif savedresult.endswith('_deltadepths'):
                            plotlabel = 'starspots effect on transit depth'
                        elif savedresult.endswith('_lightcurves'):
                            plotlabel = 'lightcurves for various wavelengths'
                        else:
                            plotlabel = 'more starspot info'
                        visitor.add_image(
                            '...',
                            '------ '
                            + plotlabel
                            + ' for planet '
                            + p
                            + ' ------',
                            self['data'][p][savedresult],
                        )


class PopulationSV(ExcaliburSV):
    '''transit.population view'''

    def __init__(self, name):
        '''__init__ ds'''
        ExcaliburSV.__init__(self, name, dawgie.VERSION(1, 0, 0))

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''view ds'''
        if 'IMPARAMS' in self['data']:
            visitor.add_primitive('Spectrum Instrument Model Distribution')
            for key in self['data']['IMPARAMS']:
                data = self['data']['IMPARAMS'][key]
                bins = data['bins'] if 'bins' in data else 'auto'
                distrplot(key, data['values'], visitor, fit_t=True, bins=bins)
        else:
            visitor.add_primitive('No instrument model statistics detected.')

    pass


# ------------- ------------------------------------------------------
# -- HELPER FUNCTIONS ------------------------------------------------
def merge_mean(data, depth=0):
    '''merge_mean ds'''
    # base cases
    if depth == 0 or len(data) < 2:
        return [data]
    # now recursively build list of increasingly averaged data
    modified_data = []
    for idx in range(int(len(data) / 2)):
        first = idx * 2
        sec = first + 1
        modified_data.append(
            [np.mean([a, b]) for a, b in zip(data[first], data[sec])]
        )
    return [data] + merge_mean(modified_data, depth - 1)


def mad(data):
    '''mad ds'''
    median = np.median(data)
    diff = np.abs(data - median)
    mad_est = np.median(diff)
    return mad_est


def calculate_bounds(data, z_thresh=3.5):
    '''computes outlier cutoffs'''
    MAD = mad(data)
    median = np.median(data)
    const = (
        z_thresh * MAD / 0.6745
    )  # convert to z-val under Normality assumption
    return (median - const, median + const)


def upper_outlier_mask(data):
    '''upper_outlier_mask ds'''
    _, upbound = calculate_bounds(data)
    return np.array(data) > upbound


def distrplot(title, values, visitor, units=None, fit_t=False, bins='auto'):
    '''distrplot ds'''
    myfig = plt.figure()
    plt.title(title)
    # CAREFUL: these args might not be in the right order now, with new data/data2
    outlier_aware_hist(
        np.array(values), None, *calculate_bounds(values), bins=bins
    )
    plt.ylabel('Density')
    if units is None:
        plt.xlabel('Estimate')
    else:
        plt.xlabel(f'Estimate [{units}]')
    if fit_t:
        cauchy_fit = cauchy.fit(values)
        t_fit = t.fit(values)
        norm_fit = norm.fit(values)
        xlim = plt.xlim()
        x = np.arange(xlim[0], xlim[1], (xlim[1] - xlim[0]) / 1000)
        plt.plot(
            x,
            cauchy.pdf(x, loc=cauchy_fit[0], scale=cauchy_fit[1]),
            label='fit Lorentzian',
        )
        plt.plot(
            x,
            t.pdf(x, df=t_fit[0], loc=t_fit[1], scale=t_fit[2]),
            label=f'fit T ({t_fit[0]:.1f} DF)',
        )
        plt.plot(
            x,
            norm.pdf(x, loc=norm_fit[0], scale=norm_fit[1]),
            label='fit Gaussian',
        )
        visitor.add_primitive(
            f'{title} t fit: df={t_fit[0]:.5f}, loc={t_fit[1]:.6f}, scale={t_fit[2]:.6f}'
        )
        visitor.add_primitive(
            f'{title} Gaussian fit: loc={norm_fit[0]:.6f}, scale={norm_fit[1]:.6f}'
        )
        pass
    plt.legend()
    save_plot_toscreen(myfig, visitor)
    return


# -------- -----------------------------------------------------------
