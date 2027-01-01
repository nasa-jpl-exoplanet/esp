'''bokeh figures for the console state vectors'''

import math
import numpy
import re
import warnings
import bokeh.models
import bokeh.layouts
import bokeh.plotting

PANEL_HEIGHT = 300
PANEL_WIDTH = 400
# CPU axis: linear from 0 up to this many hours, logarithmic above it
CPU_LINEAR_BELOW = 0.5
# height of that linear part, where 1 is one factor of ten on the log part
CPU_LINEAR_HEIGHT = 0.2
# fewest labels wanted on the CPU time axis
CPU_MIN_LABELS = 5


def cpu_position(hours):
    '''
    height of a CPU time on the axis: the linear part comes first,
    then one unit for each factor of ten
    '''
    if hours <= CPU_LINEAR_BELOW:
        return CPU_LINEAR_HEIGHT * hours / CPU_LINEAR_BELOW
    return CPU_LINEAR_HEIGHT + math.log10(hours / CPU_LINEAR_BELOW)


# picks round numbers of hours for the range on screen and returns their
# heights on the axis
CPU_TICKS = '''
const hours = (p) => p <= height ? p / height * low : low * 10 ** (p - height)
const pos = (h) => h <= low ? height * h / low : height + Math.log10(h / low)
const round = (h) => Number(h.toPrecision(6))
const lo = hours(Math.max(cb_data.start, 0)), hi = hours(cb_data.end)
const inside = (h) => h >= lo && h <= hi
let ticks = []
// fill in more of the log part until there are enough labels
for (const steps of [[1], [1, 2, 5], [1, 1.5, 2, 3, 4, 5, 7]]) {
    ticks = [0, low]  // only the two ends of the narrow linear part
    for (let d = -3; d < 7; d++) {
        for (const m of steps) {
            const h = round(m * 10 ** d)
            if (h > low) ticks.push(h)
        }
    }
    ticks = ticks.filter(inside)
    if (ticks.length >= wanted) return ticks.map(pos)
}
// very narrow range: evenly spaced hours
const rough = (hi - lo) / wanted
const size = 10 ** Math.floor(Math.log10(rough))
const step = size * [5, 2, 1].find((m) => m * size <= rough)
ticks = []
for (let i = Math.ceil(lo / step); i * step <= hi; i++) ticks.push(pos(round(i * step)))
return ticks
'''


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


# redraws one pair of figures for what the drop downs say
REDRAW = '''
    const lookup = (d, k) => d.get ? d.get(k) : d[k]
    const T = tasks.indexOf(task.value)
    const rows = Array.from(cds.data.talg, (t) => t === T)
    // only choices that have data for this Task.Algorithm
    const found = new Set(Array.from(cds.data[key]).filter((v, i) => rows[i]))
    const usable = (list) => list.filter((n) => found.has(names.indexOf(n)))
    let menu = usable(names)
    if (star !== null) {
        const members = (s) => usable(Array.from(lookup(groups, s)))
        const all = groups.keys ? Array.from(groups.keys()) : Object.keys(groups)
        const stars = all.filter((s) => members(s).length > 0)
        // stay on the star of the choice on show, if it still has data
        let current = star.value
        if (!stars.includes(current)) {
            current = (latest ? stars[stars.length - 1] : stars[0]) ?? ''
        }
        star.options = stars
        menu = current === '' ? [] : members(current)
        if (star.value !== current) {
            select.options = menu
            if (!menu.includes(select.value)) {
                select.value = latest ? menu[menu.length - 1] : menu[0]
            }
            star.value = current
        }
    }
    select.options = menu
    if (!menu.includes(select.value)) {
        select.value = (latest ? menu[menu.length - 1] : menu[0]) ?? ''
    }
    const N = names.indexOf(select.value)
    const shown = rows.map((r, i) => r && cds.data[key][i] === N)
    // give only the names that have a dot a place on the x axis
    const x = Array.from(cds.data[xkey])
    const here = Array.from(new Set(x.filter((v, i) => shown[i]))).sort((a, b) => a - b)
    cds.data.xpos = x.map((v, i) => shown[i] ? here.indexOf(v) : NaN)
    axis.data = {name: here.map((i) => labels[i])}
    keep.booleans = shown
    cds.change.emit()
    for (const [col, span] of [['cpu', cpu], ['mem', mem]]) {
        const v = Array.from(cds.data[col === 'cpu' ? 'cpu_h' : col])
            .filter((y, i) => shown[i] && Number.isFinite(y))
            .sort((a, b) => a - b)
        const m = Math.floor(v.length / 2)
        let y = v.length % 2 ? v[m] : (v[m - 1] + v[m]) / 2
        if (col === 'cpu') {
            y = y <= low ? height * y / low : height + Math.log10(y / low)
        }
        span.location = y
        span.visible = v.length > 0
    }
'''


def plot_selection(
    data,
    title,
    select_by,
    x_axis,
    task,
    latest=False,
    sides=('left', 'right'),
    grouped=False,
):
    '''
    CPU time and memory figures, with a drop down that picks the rows
    select_by: (column, {name: index}) filtered by the drop down
    x_axis: (column, {name: index}, axis label)
    task: (Task.Algorithm drop down, {name: index}) which also filters the rows
    latest: start on the last choice instead of the first
    sides: y axis location of the CPU and memory figures
    grouped: add a drop down that narrows the choices, by star name for
             targets and by hundreds for run IDs
    '''
    # pylint: disable=too-many-arguments,too-many-locals
    # pylint: disable=too-many-positional-arguments,too-many-statements
    key, choices = select_by
    xkey, xnames, xlabel = x_axis
    options = [str(name) for name in sorted(choices, key=choices.get)]
    labels = [str(name) for name in sorted(xnames, key=xnames.get)]
    task_select, talgs = task
    tasks = sorted(talgs, key=talgs.get)
    # only choices that have data for the Task.Algorithm on show
    found = {
        n
        for t, n in zip(data['talg'], data[key])
        if t == talgs[task_select.value]
    }
    menu = [name for i, name in enumerate(options) if i in found]
    groups = {}
    first_star = None
    if grouped:
        group_title, group_by = {
            'tid': ('Star name:', group_by_star),
            'rid': ('Run ID range:', group_by_hundreds),
        }[key]
        groups = group_by(options)
        stars = group_by(menu)
        if stars:
            first_star = list(stars)[-1 if latest else 0]
        menu = stars.get(first_star, [])
    value = (menu[-1] if latest else menu[0]) if menu else ''
    start = options.index(value) if value else -1
    # stored in seconds, plotted in hours; a copy leaves the state vector alone
    hours = [v / 3600 for v in data['cpu']]
    data = dict(
        data,
        cpu=[cpu_position(h) for h in hours],
        cpu_h=hours,
    )
    first = [
        t == talgs[task_select.value] and n == start
        for t, n in zip(data['talg'], data[key])
    ]
    # x positions count only the names that have a dot, so there are no holes
    here = sorted({x for x, keeper in zip(data[xkey], first) if keeper})
    data['xpos'] = [
        here.index(x) if keeper else math.nan
        for x, keeper in zip(data[xkey], first)
    ]
    cds = bokeh.models.ColumnDataSource(data=data)
    # the name at each x position, replaced by the drop down callback
    axis = bokeh.models.ColumnDataSource(
        data={'name': [labels[i] for i in here]}
    )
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
        )
        fig.scatter(
            'xpos',
            col,
            marker='circle',
            size=8,
            color='blue',
            source=cds,
            view=view,
        )
        fig.xaxis.axis_label = xlabel
        fig.xaxis.ticker = bokeh.models.BasicTicker(
            min_interval=1, num_minor_ticks=0
        )
        fig.xaxis.formatter = bokeh.models.CustomJSTickFormatter(
            args={'axis': axis}, code='return axis.data.name[tick] ?? "";'
        )
        fig.xaxis.major_label_orientation = math.pi / 4
        fig.yaxis.axis_label = ylabel
        if col == 'cpu':
            # ticks sit at axis heights but are labelled in hours
            fig.yaxis.ticker = bokeh.models.CustomJSTicker(
                args={
                    'low': CPU_LINEAR_BELOW,
                    'height': CPU_LINEAR_HEIGHT,
                    'wanted': CPU_MIN_LABELS,
                },
                major_code=CPU_TICKS,
            )
            fig.yaxis.formatter = bokeh.models.CustomJSTickFormatter(
                args={'low': CPU_LINEAR_BELOW, 'height': CPU_LINEAR_HEIGHT},
                code='''
const hours = tick <= height ? tick / height * low : low * 10 ** (tick - height)
return hours.toLocaleString('en-US', {maximumSignificantDigits: 6});''',
            )
            # grey line where the scale changes from linear to log
            fig.add_layout(
                bokeh.models.Span(
                    location=CPU_LINEAR_HEIGHT,
                    dimension='width',
                    line_color='gray',
                    line_dash='dotted',
                )
            )
        # median of the points on show, moved by the drop down callback
        # the median is taken in real units, then placed on the axis
        real = data['cpu_h'] if col == 'cpu' else data[col]
        shown = numpy.array(
            [v for v, keeper in zip(real, first) if keeper], dtype=float
        )
        shown = shown[numpy.isfinite(shown)]
        middle = float(numpy.median(shown)) if shown.size else None
        if col == 'cpu' and middle is not None:
            middle = cpu_position(middle)
        median = bokeh.models.Span(
            location=middle,
            dimension='width',
            line_color='red',
            line_dash='dashed',
        )
        fig.add_layout(median)
        medians[col] = median
        figs.append(fig)
    figs[1].x_range = figs[0].x_range
    select = bokeh.models.Select(title=title, value=value, options=menu)
    star = None
    if grouped:
        star = bokeh.models.Select(
            title=group_title, value=first_star, options=list(stars)
        )
    redraw = bokeh.models.CustomJS(
        args={
            'cds': cds,
            'keep': keep,
            'key': key,
            'xkey': xkey,
            'labels': labels,
            'axis': axis,
            'names': options,
            'latest': latest,
            'select': select,
            'star': star,
            'groups': groups,
            'task': task_select,
            'tasks': tasks,
            'cpu': medians['cpu'],
            'mem': medians['mem'],
            'low': CPU_LINEAR_BELOW,
            'height': CPU_LINEAR_HEIGHT,
        },
        code=REDRAW,
    )
    # either drop down redraws these figures
    select.js_on_change('value', redraw)
    task_select.js_on_change('value', redraw)
    if not grouped:
        return select, figs
    star.js_on_change(
        'value',
        bokeh.models.CustomJS(
            args={
                'select': select,
                'groups': groups,
                'cds': cds,
                'key': key,
                'names': options,
                'task': task_select,
                'tasks': tasks,
                'latest': latest,
            },
            code='''
    // a plain object or a Map, depending on the BokehJS version
    const all = groups.get ? groups.get(cb_obj.value) : groups[cb_obj.value]
    if (all === undefined) return
    const T = tasks.indexOf(task.value)
    const found = new Set(
        Array.from(cds.data[key]).filter((v, i) => cds.data.talg[i] === T)
    )
    const menu = Array.from(all).filter((n) => found.has(names.indexOf(n)))
    select.options = menu
    // changing the value redraws the figures
    if (!menu.includes(select.value)) {
        select.value = latest ? menu[menu.length - 1] : menu[0]
    }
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


def group_by_hundreds(run_ids):
    '''{'xx': [run IDs below 100], '1xx': [100 to 199], ...} in order'''
    groups = {}
    for run_id in sorted(run_ids, key=int):
        hundred = int(run_id) // 100
        groups.setdefault(f'{hundred or ""}xx', []).append(run_id)
    return groups
