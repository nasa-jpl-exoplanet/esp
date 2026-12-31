import math
import numpy
import re
import warnings
import bokeh.models
import bokeh.layouts
import bokeh.plotting

PANEL_HEIGHT = 300
PANEL_WIDTH = 400

def find_items(base, value):
    return [v == value for v in base]


def plot_cube(data, algs, rids, tns, max_rids):
    # plotting is a mess because have to keep handles on so much stuff
    # pylint: disable=too-many-locals,use-dict-literal
    an = next(iter(algs))
    tn = next(iter(tns))
    ff = bokeh.models.BooleanFilter(find_items(data['algn'], an))
    fv = bokeh.models.CDSView(filter=ff)
    sf = bokeh.models.BooleanFilter(find_items(data['tn'], tn))
    sv = bokeh.models.CDSView(filter=sf)
    tf0 = bokeh.models.BooleanFilter(
        [
            a and not b and not c
            for a, b, c in zip(max_rids, ff.booleans, sf.booleans)
        ]
    )
    tf1 = bokeh.models.BooleanFilter(
        [a and b for a, b in zip(max_rids, ff.booleans)]
    )
    tf2 = bokeh.models.BooleanFilter(
        [a and b for a, b in zip(max_rids, sf.booleans)]
    )
    tv0 = bokeh.models.CDSView(filter=tf0)
    tv1 = bokeh.models.CDSView(filter=tf1)
    tv2 = bokeh.models.CDSView(filter=tf2)
    cds = bokeh.models.ColumnDataSource(data=data)
    top = bokeh.plotting.figure(
        active_drag='pan',
        active_scroll='wheel_zoom',
        height=PANEL_HEIGHT,
        title='Top View',
        toolbar_location='above',
        tools='hover,pan,reset,wheel_zoom',
        tooltips=[("ID", "@rid.@tn.@algn")],
        width=PANEL_WIDTH,
        y_axis_location='right',
    )
    t0 = top.scatter(
        x='tid', y='alg', color='blue', marker='circle', source=cds, view=tv0
    )
    t1 = top.scatter(
        x='tid', y='alg', color='green', marker='circle', source=cds, view=tv1
    )
    t2 = top.scatter(
        x='tid', y='alg', color='red', marker='circle', source=cds, view=tv2
    )
    top.select_one(bokeh.models.HoverTool).renderers = [t0, t1, t2]
    top.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {sorted(tns)};
return labels[tick];''')
    top.xaxis.major_label_orientation = math.pi / 2
    top.yaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {sorted(algs)};
return labels[tick];''')
    front = bokeh.plotting.figure(
        active_drag='pan',
        active_scroll='xwheel_zoom',
        height=PANEL_HEIGHT,
        title=f'Front View of plane {an}',
        title_location='below',
        tools='pan,xwheel_zoom',
        width=PANEL_WIDTH,
        x_axis_location='above',
    )
    front.toolbar_location = None
    front.scatter(
        x='tid', y='rid', color='green', marker='x', source=cds, view=fv
    )
    front.yaxis.axis_label = 'Run ID'
    front.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {sorted(rids)};
return labels[tick];''')
    front.xaxis.major_label_text_font_size = "0pt"
    front.x_range = top.x_range
    side = bokeh.plotting.figure(
        active_drag='pan',
        active_scroll='ywheel_zoom',
        height=PANEL_HEIGHT,
        title=f'Side View of Plane {tn}',
        tools='pan,ywheel_zoom',
        width=PANEL_WIDTH,
    )
    side.toolbar_location = None
    side.scatter(x='rid', y='alg', color='red', marker='x', source=cds, view=sv)
    side.xaxis.axis_label = 'Run ID'
    side.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {sorted(rids)};
return labels[tick];''')
    side.yaxis.major_label_text_font_size = "0pt"
    side.y_range = top.y_range
    htcb = bokeh.models.CustomJS(
        args=dict(
            cds=cds,
            front=front,
            side=side,
            ff=ff,
            sf=sf,
            tf0=tf0,
            tf1=tf1,
            tf2=tf2,
            mxr=max_rids,
        ),
        code='''
    const {indices} = cb_data.index
    if (indices.length > 0) {
       let an = cds.data["algn"][indices[0]]
       let tn = cds.data["tn"][indices[0]]
       front.title.text = "Front View of Plane " + an
       side.title.text = "Side View of Plane " + tn
       for (let i = 0; i < ff.booleans.length; i++) {
          ff.booleans[i] = cds.data["algn"][i] === an
          sf.booleans[i] = cds.data["tn"][i] === tn
          tf0.booleans[i] = mxr[i] && !ff.booleans[i] && !sf.booleans[i]
          tf1.booleans[i] = mxr[i] && ff.booleans[i]
          tf2.booleans[i] = mxr[i] && sf.booleans[i]
       }
       ff.change.emit()
       sf.change.emit()
       tf0.change.emit()
       tf1.change.emit()
       tf2.change.emit()
    }
    ''',
    )
    ht0 = bokeh.models.HoverTool(
        callback=htcb,
        renderers=[t0],
        tooltips=[],
    )
    ht1 = bokeh.models.HoverTool(
        callback=htcb,
        renderers=[t1],
        tooltips=[],
    )
    ht2 = bokeh.models.HoverTool(
        callback=htcb,
        renderers=[t2],
        tooltips=[],
    )
    top.add_tools(ht0, ht1, ht2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=UserWarning)
        fig = bokeh.layouts.gridplot(
            [
                [top, side],
                [
                    front,
                ],
            ],
            toolbar_location='above',
        )
    return fig


def plot_selection(
    data, title, select_by, x_axis, task, latest=False, sides=('left', 'right'),
    grouped=False
):
    '''
    CPU time and memory figures, with a drop down that picks the rows
    select_by: (column, {name: index}) filtered by the drop down
    x_axis: (column, {name: index}, axis label)
    task: (Task.Algorithm drop down, {name: index}) which also filters the rows
    latest: start on the last choice instead of the first
    sides: y axis location of the CPU and memory figures
    grouped: add a Star name drop down that narrows the choices
    '''
    # pylint: disable=too-many-locals
    key, choices = select_by
    xkey, xnames, xlabel = x_axis
    options = [str(name) for name in sorted(choices, key=choices.get)]
    labels = [str(name) for name in sorted(xnames, key=xnames.get)]
    start = len(options) - 1 if latest else 0
    task_select, talgs = task
    tasks = sorted(talgs, key=talgs.get)
    menu = options
    if grouped:
        groups = group_by_star(options)
        first_star, menu = next(iter(groups.items()))
        start = options.index(menu[0])
    # stored in seconds, plotted in hours; a copy leaves the state vector alone
    data = dict(data, cpu=[v / 3600 for v in data['cpu']])
    cds = bokeh.models.ColumnDataSource(data=data)
    first = [
        t == talgs[task_select.value] and n == start
        for t, n in zip(data['talg'], data[key])
    ]
    keep = bokeh.models.BooleanFilter(first)
    view = bokeh.models.CDSView(filter=keep)
    figs = []
    medians = {}
    for col, ylabel, side in [
        ('cpu', 'CPU time, user+system [h]', sides[0]),
        ('mem', 'Memory [MB]', sides[1]),
    ]:
        fig = bokeh.plotting.figure(
            height=PANEL_HEIGHT,
            tools='pan,ywheel_zoom,box_zoom,xwheel_zoom,save,reset',
            width=PANEL_WIDTH,
            y_axis_location=side,
            y_axis_type='log' if col == 'cpu' else 'linear',
        )
        fig.scatter(
            xkey, col, marker='circle', size=8, color='blue', source=cds, view=view
        )
        fig.xaxis.axis_label = xlabel
        fig.xaxis.ticker = bokeh.models.BasicTicker(
            min_interval=1, num_minor_ticks=0
        )
        fig.xaxis.formatter = bokeh.models.CustomJSTickFormatter(
            code=f'''
var labels = {labels};
return labels[tick] ?? "";'''
        )
        fig.xaxis.major_label_orientation = math.pi / 4
        fig.yaxis.axis_label = ylabel
        if col == 'cpu':
            # write the hours out in full instead of powers of ten
            fig.yaxis.formatter = bokeh.models.CustomJSTickFormatter(
                code='''
return tick.toLocaleString('en-US', {maximumSignificantDigits: 6});'''
            )
        # median of the points on show, moved by the drop down callback
        shown = numpy.array(
            [v for v, keeper in zip(data[col], first) if keeper], dtype=float
        )
        shown = shown[numpy.isfinite(shown)]
        median = bokeh.models.Span(
            location=float(numpy.median(shown)) if shown.size else None,
            dimension='width',
            line_color='red',
            line_dash='dashed',
        )
        fig.add_layout(median)
        medians[col] = median
        figs.append(fig)
    figs[1].x_range = figs[0].x_range
    select = bokeh.models.Select(
        title=title, value=options[start], options=menu
    )
    redraw = (
        bokeh.models.CustomJS(
            args={
                'cds': cds,
                'keep': keep,
                'key': key,
                'names': options,
                'select': select,
                'task': task_select,
                'tasks': tasks,
                'cpu': medians['cpu'],
                'mem': medians['mem'],
            },
            code='''
    const N = names.indexOf(select.value)
    const T = tasks.indexOf(task.value)
    const shown = Array.from(cds.data[key], (v, i) => v === N && cds.data.talg[i] === T)
    keep.booleans = shown
    cds.change.emit()
    for (const [col, span] of [['cpu', cpu], ['mem', mem]]) {
        const v = Array.from(cds.data[col])
            .filter((y, i) => shown[i] && Number.isFinite(y))
            .sort((a, b) => a - b)
        const m = Math.floor(v.length / 2)
        span.location = v.length % 2 ? v[m] : (v[m - 1] + v[m]) / 2
        span.visible = v.length > 0
    }
        ''',
        )
    )
    # either drop down redraws these figures
    select.js_on_change('value', redraw)
    task_select.js_on_change('value', redraw)
    if not grouped:
        return select, figs
    star = bokeh.models.Select(
        title='Star name:', value=first_star, options=list(groups)
    )
    star.js_on_change(
        'value',
        bokeh.models.CustomJS(
            args={'select': select, 'groups': groups},
            code='''
    // a plain object or a Map, depending on the BokehJS version
    const names = groups.get ? groups.get(cb_obj.value) : groups[cb_obj.value]
    select.options = names
    select.value = names[0]  // this redraws the figures
        ''',
        ),
    )
    return bokeh.layouts.row(star, select), figs


def unravel(n, src, by, idx):
    for x, ys in by.items():
        dm = numpy.empty(len(ys))
        tm = numpy.empty(len(ys))
        tw = numpy.empty(len(ys))
        for i, y in enumerate(ys):
            dm[i] = y['db_memory']
            tm[i] = y['task_memory']
            tw[i] = y['task_wall']
        dm[dm < 0] = numpy.nan
        tm[tm < 0] = numpy.nan
        tw[tw < 0] = numpy.nan
        m = dm + tm
        src['talg'].append(n)
        src['x'].append(idx[x])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            src['ym'].append(numpy.nanmedian(m))
            src['ymn'].append(numpy.nanmin(m))
            src['ymx'].append(numpy.nanmax(m))
            src['yt'].append(numpy.nanmedian(tw))
            src['ytn'].append(numpy.nanmin(tw))
            src['ytx'].append(numpy.nanmax(tw))


def unravel_pairs(src, pairs, talgs, tns, rids):
    '''One row per (task.algorithm, target, run ID)'''
    for (name, target, rid), ys in sorted(pairs.items()):
        src['talg'].append(talgs[name])
        src['tid'].append(tns[target])
        src['rid'].append(rids[rid])
        cpu = numpy.array(
            [[y['task_system'], y['task_user']] for y in ys], dtype=float
        )
        mem = numpy.array(
            [[y['db_memory'], y['task_memory']] for y in ys], dtype=float
        )
        cpu[cpu < 0] = numpy.nan
        mem[mem < 0] = numpy.nan
        for col, values in [
            ('cpu', cpu.sum(axis=1)),
            ('mem', mem.sum(axis=1) / 1024),  # dawgie records kilobytes
        ]:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                src[col].append(numpy.nanmedian(values))
                src[col + 'n'].append(numpy.nanmin(values))
                src[col + 'x'].append(numpy.nanmax(values))


def star_name(target):
    '''the name without its number: HAT-P-26 -> HAT-P, 55 Cnc -> Cnc'''
    found = re.match(r'(.*?[^\s-])[\s-]+J?\d', target) or re.match(
        r'([A-Za-z]+)\d', target
    )
    if found:
        return found.group(1)
    return (target.split() or [target])[-1]


def group_by_star(names):
    '''{star name: [targets]}, both in alphabetical order'''
    groups = {}
    for name in sorted(names, key=str.casefold):
        groups.setdefault(star_name(name), []).append(name)
    return dict(sorted(groups.items(), key=lambda item: item[0].casefold()))