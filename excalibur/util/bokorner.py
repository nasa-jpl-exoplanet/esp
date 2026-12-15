'''bokeh implementation of corner plotting

originally authored by Gemini
'''

# AI's code of shame:
# pylint: disable=too-many-arguments,too-many-positional-arguments
# pylint: disable=too-many-locals
# pylint: disable=too-many-branches,too-many-nested-blocks,too-many-statements
# pylint: disable=invalid-name,use-dict-literal,unused-variable
import numpy as np
from scipy.ndimage import gaussian_filter
from bokeh.layouts import gridplot
from bokeh.models import Range1d, Span
from bokeh.plotting import figure


def _quantile(x, q, weights=None):
    """Compute weighted quantiles matching corner.py's behavior."""
    x = np.atleast_1d(x)
    q = np.atleast_1d(q)
    if weights is None:
        return np.quantile(x, q)
    idx = np.argsort(x)
    x_sorted = x[idx]
    w_sorted = np.asarray(weights)[idx]
    cdf = np.cumsum(w_sorted) - 0.5 * w_sorted
    cdf /= cdf[-1]
    return np.interp(q, cdf, x_sorted)


def hist2d_bokeh(
    p,
    x,
    y,
    bins=20,
    ranges=None,
    weights=None,
    levels=None,
    smooth=None,
    color="#1f77b4",
    plot_datapoints=True,
    plot_density=True,
    plot_contours=True,
    fill_contours=False,
    contour_kwargs=None,
    data_kwargs=None,
):
    """Render a 2D histogram with density contours and outlier points onto a Bokeh figure."""
    if levels is None:
        # Default corner.py levels: 0.5, 1.0, 1.5, 2.0 sigma in 2D
        levels = 1.0 - np.exp(-0.5 * np.arange(0.5, 2.1, 0.5) ** 2)

    H, X, Y = np.histogram2d(
        x.flatten(), y.flatten(), bins=bins, range=ranges, weights=weights
    )
    if smooth is not None:
        H = gaussian_filter(H, smooth)

    # Compute density levels from flattened bin counts
    Hflat = H.flatten()
    inds = np.argsort(Hflat)[::-1]
    Hflat = Hflat[inds]
    sm = np.cumsum(Hflat)
    sm /= sm[-1]
    V = np.empty(len(levels))
    for i, v0 in enumerate(levels):
        try:
            V[i] = Hflat[sm <= v0][-1]
        except IndexError:
            V[i] = Hflat[0]
    V.sort()
    m = np.diff(V) == 0
    while np.any(m):
        V[np.where(m)[0][0]] *= 1.0 - 1e-4
        m = np.diff(V) == 0
    V.sort()

    # Bin centers
    X1 = 0.5 * (X[1:] + X[:-1])
    Y1 = 0.5 * (Y[1:] + Y[:-1])

    # Extend grid by 2 bins on each side so edge contours close properly
    H2 = H.min() + np.zeros((H.shape[0] + 4, H.shape[1] + 4))
    H2[2:-2, 2:-2] = H
    H2[2:-2, 1] = H[:, 0]
    H2[2:-2, -2] = H[:, -1]
    H2[1, 2:-2] = H[0]
    H2[-2, 2:-2] = H[-1]
    H2[1, 1] = H[0, 0]
    H2[1, -2] = H[0, -1]
    H2[-2, 1] = H[-1, 0]
    H2[-2, -2] = H[-1, -1]

    X2 = np.concatenate(
        [
            X1[0] + np.array([-2, -1]) * np.diff(X1[:2]),
            X1,
            X1[-1] + np.array([1, 2]) * np.diff(X1[-2:]),
        ]
    )
    Y2 = np.concatenate(
        [
            Y1[0] + np.array([-2, -1]) * np.diff(Y1[:2]),
            Y1,
            Y1[-1] + np.array([1, 2]) * np.diff(Y1[-2:]),
        ]
    )

    # 1. Scatter points (either all points or only those outside the lowest contour)
    if plot_datapoints:
        d_kwargs = dict(size=2, color=color, alpha=0.35)
        if data_kwargs:
            d_kwargs.update(data_kwargs)

        if plot_contours:
            ix = np.clip(np.digitize(x, X) - 1, 0, H.shape[0] - 1)
            iy = np.clip(np.digitize(y, Y) - 1, 0, H.shape[1] - 1)
            mask = H[ix, iy] < V[0]
            px, py = x[mask], y[mask]
        else:
            px, py = x, y

        p.scatter(px, py, **d_kwargs)

    # 2. Density heatmap background
    if plot_density and not fill_contours:
        alphas = np.linspace(0.0, 0.5, 256)
        palette = [f"{color}{int(a * 255):02x}" for a in alphas]
        p.image(
            image=[H.T],
            x=X[0],
            y=Y[0],
            dw=X[-1] - X[0],
            dh=Y[-1] - Y[0],
            palette=palette,
        )

    # 3. Contours using Bokeh's native contour() glyph
    if plot_contours:
        contour_levels = np.append(V, H2.max())
        c_kwargs = dict(line_color=color, line_width=1.5)
        if fill_contours:
            n_bands = len(contour_levels) - 1
            alphas = np.linspace(0.15, 0.75, n_bands)
            c_kwargs["fill_color"] = [
                f"{color}{int(a * 255):02x}" for a in alphas
            ]
        if contour_kwargs:
            c_kwargs.update(contour_kwargs)
# TEST_BOK
#possible fix for bokeh graphs not working
        if len(contour_levels) > 1 and np.all(np.diff(contour_levels) > 0):
            p.contour(X2, Y2, H2.T, levels=contour_levels, **c_kwargs)


def corner(
    data,
    bins=20,
    ranges=None,
    weights=None,
    color="#1f77b4",
    smooth=None,
    smooth1d=None,
    labels=None,
    show_titles=False,
    title_fmt=".2f",
    title_quantiles=None,
    truths=None,
    truth_color="#d62728",
    quantiles=None,
    subplot_size=220,
    max_n_ticks=4,
    plot_datapoints=True,
    plot_density=True,
    plot_contours=True,
    fill_contours=False,
    levels=None,
):
    """Create a Bokeh corner plot from multidimensional samples (save tool only)."""
    if isinstance(data, dict):
        if labels is None:
            labels = list(data.keys())
        xs = np.column_stack([np.asarray(v) for v in data.values()])
    else:
        xs = np.atleast_2d(np.asarray(data))
        if xs.shape[0] < xs.shape[1]:
            xs = xs.T

    nsamples, ndim = xs.shape
    if labels is None:
        labels = [f"x[{i}]" for i in range(ndim)]

    if isinstance(bins, int):
        bins = [bins] * ndim

    if ranges is None:
        resolved_ranges = []
        for i in range(ndim):
            xmin, xmax = xs[:, i].min(), xs[:, i].max()
            if truths is not None and truths[i] is not None:
                xmin = min(xmin, truths[i])
                xmax = max(xmax, truths[i])
            pad = 0.05 * (xmax - xmin) if xmax > xmin else 1.0
            resolved_ranges.append((xmin - pad, xmax + pad))
    else:
        resolved_ranges = list(ranges)

    x_ranges = [Range1d(r[0], r[1]) for r in resolved_ranges]
    # y_ranges = [Range1d(r[0], r[1]) for r in resolved_ranges]

    grid = [[None for _ in range(ndim)] for _ in range(ndim)]

    for i in range(ndim):
        for j in range(ndim):
            if j > i:
                continue

            is_diag = i == j
            is_bottom = i == ndim - 1
            is_left = (j == 0) and (not is_diag)

            w = subplot_size + (45 if is_left else 0)
            h = (
                subplot_size
                + (40 if is_bottom else 0)
                + (25 if (is_diag and show_titles) else 0)
            )

            p = figure(
                width=w,
                height=h,
                x_range=x_ranges[j],
                # y_range=None if is_diag else y_ranges[i],
                tools="save",
                active_drag=None,
                active_scroll=None,
                min_border_left=45 if is_left else 5,
                min_border_bottom=40 if is_bottom else 5,
                min_border_top=25 if (is_diag and show_titles) else 5,
                min_border_right=5,
            )

            p.grid.visible = False
            p.xaxis.ticker.desired_num_ticks = max_n_ticks
            p.yaxis.ticker.desired_num_ticks = max_n_ticks

            if not is_bottom:
                p.xaxis.major_label_text_font_size = "0pt"
                p.xaxis.major_tick_line_color = None
                p.xaxis.minor_tick_line_color = None
            else:
                p.xaxis.axis_label = labels[j]

            if not is_left:
                p.yaxis.major_label_text_font_size = "0pt"
                p.yaxis.major_tick_line_color = None
                p.yaxis.minor_tick_line_color = None
            else:
                p.yaxis.axis_label = labels[i]

            # Diagonal: 1D Marginal Histogram
            if is_diag:
                n_hist, edges = np.histogram(
                    xs[:, i],
                    bins=bins[i],
                    range=resolved_ranges[i],
                    weights=weights,
                    density=True,
                )
                if smooth1d is not None:
                    n_hist = gaussian_filter(n_hist, smooth1d)

                step_x = np.repeat(edges, 2)[1:-1]
                step_y = np.repeat(n_hist, 2)
                p.line(step_x, step_y, line_color=color, line_width=1.8)
                p.varea(
                    x=step_x, y1=0, y2=step_y, fill_color=color, fill_alpha=0.12
                )
                p.y_range.start = 0
                p.y_range.end = n_hist.max() * 1.15

                if quantiles:
                    q_vals = _quantile(xs[:, i], quantiles, weights=weights)
                    for qv in q_vals:
                        p.add_layout(
                            Span(
                                location=qv,
                                dimension="height",
                                line_color=color,
                                line_dash="dashed",
                                line_width=1.2,
                            )
                        )

                if show_titles:
                    tq = (
                        title_quantiles
                        if title_quantiles is not None
                        else [0.16, 0.5, 0.84]
                    )
                    q_lo, q_mid, q_hi = _quantile(xs[:, i], tq, weights=weights)
                    fmt = f"{{0:{title_fmt}}}".format
                    p.title.text = (
                        f"{labels[i]} = {fmt(q_mid)} "
                        f"(+{fmt(q_hi - q_mid)} / -{fmt(q_mid - q_lo)})"
                    )
                    p.title.text_font_size = "10pt"
                    p.title.align = "center"

                if truths is not None and truths[i] is not None:
                    p.add_layout(
                        Span(
                            location=truths[i],
                            dimension="height",
                            line_color=truth_color,
                            line_width=1.5,
                        )
                    )

            # Lower Triangle: 2D Joint Distribution
            else:
                hist2d_bokeh(
                    p,
                    xs[:, j],
                    xs[:, i],
                    bins=[bins[j], bins[i]],
                    ranges=[resolved_ranges[j], resolved_ranges[i]],
                    weights=weights,
                    levels=levels,
                    smooth=smooth,
                    color=color,
                    plot_datapoints=plot_datapoints,
                    plot_density=plot_density,
                    plot_contours=plot_contours,
                    fill_contours=fill_contours,
                )
                if truths is not None:
                    if truths[j] is not None:
                        p.add_layout(
                            Span(
                                location=truths[j],
                                dimension="height",
                                line_color=truth_color,
                                line_width=1.5,
                            )
                        )
                        if truths[i] is not None:
                            p.add_layout(
                                Span(
                                    location=truths[i],
                                    dimension="width",
                                    line_color=truth_color,
                                    line_width=1.5,
                                )
                            )
            grid[i][j] = p
    return gridplot(grid, merge_tools=True, toolbar_location="right")


if __name__ == "main":
    from bokeh.io import show

    rng = np.random.default_rng(42)
    mean = [0.0, 2.5, -1.0]
    cov = [
        [1.0, 0.7, -0.4],
        [0.7, 1.5, -0.2],
        [-0.4, -0.2, 0.8],
    ]
    samples = rng.multivariate_normal(mean, cov, size=15_000)
    layout = corner(
        samples,
        bins=30,
        labels=["α (Alpha)", "β (Beta)", "γ (Gamma)"],
        truths=mean,
        quantiles=[0.16, 0.5, 0.84],
        show_titles=True,
        smooth=1.0,
    )
    show(layout)
