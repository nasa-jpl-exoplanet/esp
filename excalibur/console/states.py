'''state vectors to hold the processed metric data'''

import bokeh.embed
import bokeh.layouts
import bokeh.models
import bokeh.plotting
import bokeh.resources
import dawgie
import excalibur
import logging
import math
import excalibur.console.util as cu
from excalibur.console.util import PANEL_HEIGHT, PANEL_WIDTH

log = logging.getLogger(__name__)


class Accomplished(dawgie.StateVector):
    def __init__(self):
        self._version_ = dawgie.VERSION(1, 0, 0)
        self['algs'] = excalibur.ValuesDict()
        self['cube'] = excalibur.ValuesDict()
        self['maxes'] = excalibur.ValuesList()
        self['rids'] = excalibur.ValuesDict()
        self['tns'] = excalibur.ValuesDict()

    def fill(self, mds):
        # lots of temp varaibles to build the data cube in a bokeh friendly way
        # pylint: disable=too-many-locals
        algs = set()
        tns = set()
        rids = set()
        ak = []
        rk = []
        rx = {}
        tk = []
        for md in mds:
            alg = '.'.join([md.task, md.alg_name])
            algs.add(alg)
            ak.append(alg)
            rids.add(md.run_id)
            rk.append(md.run_id)
            n = '.'.join([md.target, md.task, md.alg_name])
            rx[n] = max(md.run_id, rx.get(n, -1))
            tns.add(md.target)
            tk.append(md.target)
        algs = dict((s, i) for i, s in enumerate(sorted(algs)))
        rids = dict((s, i) for i, s in enumerate(sorted(rids)))
        tns = dict((s, i) for i, s in enumerate(sorted(tns)))
        a = []
        r = []
        t = []
        maxes = []
        for i in range(len(ak)):  # pylint: disable=consider-using-enumerate
            n = tk[i] + '.' + ak[i]
            maxes.append(rk[i] == rx[n])
            a.append(algs[ak[i]])
            r.append(rids[rk[i]])
            t.append(tns[tk[i]])
        self['algs'].clear()
        self['algs'].update(algs)
        self['cube'].clear()
        self['cube'].update(
            {'alg': a, 'rid': r, 'tid': t, 'algn': ak, 'rn': rk, 'tn': tk}
        )
        self['maxes'].clear()
        self['maxes'].extend(maxes)
        self['rids'].clear()
        self['rids'].update(rids)
        self['tns'].clear()
        self['tns'].update(tns)

    def features(self):
        '''contains no features'''
        return []

    def name(self):
        '''database name'''
        return "accomplishments"

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''Show the configutation information'''
        fig = cu.plot_cube(
            self['cube'], self['algs'], self['rids'], self['tns'], self['maxes']
        )
        js, div = bokeh.embed.components(fig)
        visitor.add_declaration(None, div=div, js=js)


class CpuAndMem(dawgie.StateVector):
    '''State representation of metric data'''

    def __init__(self):
        '''init the state vector by building it from condensed form'''
        self._version_ = dawgie.VERSION(1, 0, 0)
        self['rids'] = excalibur.ValuesDict()
        self['talgs'] = excalibur.ValuesDict()
        self['tns'] = excalibur.ValuesDict()
        self['x_rid'] = excalibur.ValuesDict()
        self['x_tn'] = excalibur.ValuesDict()
        self['tn_rid'] = excalibur.ValuesDict()

    def fill(self, mds):
        self['rids'].clear()
        self['talgs'].clear()
        self['tns'].clear()
        self['x_rid'].clear()
        self['x_rid'].update(
            {
                'talg': [],
                'x': [],
                'ym': [],
                'ymn': [],
                'ymx': [],
                'yt': [],
                'ytn': [],
                'ytx': [],
            }
        )
        self['x_tn'].clear()
        self['x_tn'].update(
            {
                'talg': [],
                'x': [],
                'ym': [],
                'ymn': [],
                'ymx': [],
                'yt': [],
                'ytn': [],
                'ytx': [],
            }
        )
        self['tn_rid'].clear()
        self['tn_rid'].update(
            {
                key: []
                for key in [
                    'talg',
                    'tid',
                    'rid',
                    'cpu',
                    'cpun',
                    'cpux',
                    'mem',
                    'memn',
                    'memx',
                ]
            }
        )
        rids = set()
        table = {}
        tns = set()
        pairs = {}
        for md in mds:
            name = '.'.join([md.task, md.alg_name])
            sv = {
                'db_memory': md.sv['db_memory'].value(),
                'task_memory': md.sv['task_memory'].value(),
                'task_wall': md.sv['task_wall'].value(),
                'task_system': md.sv['task_system'].value(),
                'task_user': md.sv['task_user'].value(),
            }
            if name not in table:
                table[name] = {'byrid': {}, 'bytn': {}}
            if md.run_id not in table[name]['byrid']:
                table[name]['byrid'][md.run_id] = []
            if md.target not in table[name]['bytn']:
                table[name]['bytn'][md.target] = []
            rids.add(md.run_id)
            tns.add(md.target)
            table[name]['byrid'][md.run_id].append(sv)
            table[name]['bytn'][md.target].append(sv)
            pairs.setdefault((name, md.target, md.run_id), []).append(sv)
        self['rids'].update(dict((n, i) for i, n in enumerate(sorted(rids))))
        self['talgs'].update(dict((n, i) for i, n in enumerate(sorted(table))))
        self['tns'].update(dict((n, i) for i, n in enumerate(sorted(tns))))
        for talg in self['talgs']:
            cu.unravel(
                self['talgs'][talg],
                self['x_rid'],
                table[talg]['byrid'],
                self['rids'],
            )
            cu.unravel(
                self['talgs'][talg],
                self['x_tn'],
                table[talg]['bytn'],
                self['tns'],
            )
        cu.unravel_pairs(
            self['tn_rid'], pairs, self['talgs'], self['tns'], self['rids']
        )

    def features(self):
        '''contains no features'''
        return []

    def name(self):
        '''database name'''
        return "resource usage"

    def task_select(self):
        '''the Task.Algorithm drop down, which drives every graph'''
        return bokeh.models.Select(
            title='Task.Algorithm:',
            value=next(iter(self['talgs'])),
            options=list(self['talgs']),
        )

    def plot_resources(self, sel, side=None):
        '''
        sel: the Task.Algorithm drop down
        side: (drop down, [upper figure, lower figure]) for a third column
        '''
        # pylint: disable=too-many-locals,too-many-statements
        idx = self['talgs'][sel.value]
        rid = bokeh.models.ColumnDataSource(data=self['x_rid'])
        tn = bokeh.models.ColumnDataSource(data=self['x_tn'])
        rf = bokeh.models.BooleanFilter(
            [n == idx for n in self['x_rid']['talg']]
        )
        rv = bokeh.models.CDSView(filter=rf)
        tf = bokeh.models.BooleanFilter(
            [n == idx for n in self['x_tn']['talg']]
        )
        tv = bokeh.models.CDSView(filter=tf)
        ll = bokeh.plotting.figure(
            height=PANEL_HEIGHT,
            tools='pan,ywheel_zoom,box_zoom,xwheel_zoom,save,reset',
            width=PANEL_WIDTH,
            x_axis_location='below',
        )
        ll.segment('x', 'ytn', 'x', 'ytx', color='cyan', source=rid, view=rv)
        ll.scatter(
            'x', 'yt', marker='circle', color='blue', source=rid, view=rv
        )
        ll.xaxis.axis_label = 'Run ID'
        ll.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {list(self['rids'])};
return labels[tick];''')
        ll.xaxis.major_label_orientation = math.pi / 4
        ll.yaxis.axis_label = 'Wall Clock [d H:M:S]'
        ll.yaxis.formatter = bokeh.models.CustomJSTickFormatter(code='''
function convertSecondsToDHMS(totalSeconds) {
  totalSeconds = Number(totalSeconds);
  const days = Math.floor(totalSeconds / (24 * 3600));
  let remainingSeconds = totalSeconds % (24 * 3600);
  const hours = Math.floor(remainingSeconds / 3600);
  remainingSeconds %= 3600;
  const minutes = Math.floor(remainingSeconds / 60);
  const seconds = remainingSeconds % 60;
  let result = "";
  result += `${days} `;
  result += `${hours.toString().padStart(2, '0')}:`;
  result += `${minutes.toString().padStart(2, '0')}:`;
  result += `${seconds.toString().padStart(2, '0')}`;
  return result;
}
return convertSecondsToDHMS(tick);''')
        lr = bokeh.plotting.figure(
            height=PANEL_HEIGHT,
            tools='pan,ywheel_zoom,box_zoom,xwheel_zoom,save,reset',
            width=PANEL_WIDTH,
            x_axis_location='below',
            y_axis_location='right',
        )
        lr.segment('x', 'ytn', 'x', 'ytx', color='cyan', source=tn, view=tv)
        lr.scatter('x', 'yt', marker='circle', color='blue', source=tn, view=tv)
        lr.xaxis.axis_label = 'Target'
        lr.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {list(self['tns'])};
return labels[tick];''')
        lr.xaxis.major_label_orientation = math.pi / 4
        lr.yaxis.axis_label = 'Wall Clock [d H:M:S]'
        lr.yaxis.formatter = bokeh.models.CustomJSTickFormatter(code='''
function convertSecondsToDHMS(totalSeconds) {
  totalSeconds = Number(totalSeconds);
  const days = Math.floor(totalSeconds / (24 * 3600));
  let remainingSeconds = totalSeconds % (24 * 3600);
  const hours = Math.floor(remainingSeconds / 3600);
  remainingSeconds %= 3600;
  const minutes = Math.floor(remainingSeconds / 60);
  const seconds = remainingSeconds % 60;
  let result = "";
  result += `${days} `;
  result += `${hours.toString().padStart(2, '0')}:`;
  result += `${minutes.toString().padStart(2, '0')}:`;
  result += `${seconds.toString().padStart(2, '0')}`;
  return result;
}
return convertSecondsToDHMS(tick);''')
        ul = bokeh.plotting.figure(
            height=PANEL_HEIGHT,
            tools='pan,ywheel_zoom,box_zoom,xwheel_zoom,save,reset',
            width=PANEL_WIDTH,
            x_axis_location='above',
        )
        ul.segment('x', 'ymn', 'x', 'ymx', color='cyan', source=rid, view=rv)
        ul.scatter(
            'x', 'ym', marker='circle', color='blue', source=rid, view=rv
        )
        ul.xaxis.axis_label = 'Run ID'
        ul.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
var labels = {list(self['rids'])};
return labels[tick];''')
        ul.xaxis.major_label_orientation = math.pi / 4
        ul.yaxis.axis_label = 'Memory [B]'
        ul.yaxis.formatter = bokeh.models.CustomJSTickFormatter(code='''
function format_engineering(value) {
    if (value === 0) return "0";
    let sign = value < 0 ? "-" : "";
    let abs_value = Math.abs(value);
    let exponent = Math.floor(Math.log10(abs_value) / 3) * 3;
    let mantissa = abs_value / Math.pow(10, exponent);
    return sign + mantissa.toFixed(2) + "e" + exponent;
}
return format_engineering(tick);''')
        ur = bokeh.plotting.figure(
            height=PANEL_HEIGHT,
            tools='pan,ywheel_zoom,box_zoom,xwheel_zoom,save,reset',
            width=PANEL_WIDTH,
            x_axis_location='above',
            y_axis_location='right',
        )
        ur.segment('x', 'ymn', 'x', 'ymx', color='cyan', source=tn, view=tv)
        ur.scatter('x', 'ym', marker='circle', color='blue', source=tn, view=tv)
        ur.xaxis.axis_label = 'Target'
        ur.xaxis.formatter = bokeh.models.CustomJSTickFormatter(code=f'''
            var labels = {list(self['tns'])};
            return labels[tick];''')
        ur.xaxis.major_label_orientation = math.pi / 4
        ur.yaxis.axis_label = 'Memory [B]'
        ur.yaxis.formatter = bokeh.models.CustomJSTickFormatter(code='''
function format_engineering(value) {
    if (value === 0) return "0";
    let sign = value < 0 ? "-" : "";
    let abs_value = Math.abs(value);
    let exponent = Math.floor(Math.log10(abs_value) / 3) * 3;
    let mantissa = abs_value / Math.pow(10, exponent);
    return sign + mantissa.toFixed(2) + "e" + exponent;
}
return format_engineering(tick);''')
        sel.js_on_change(
            'value',
            bokeh.models.CustomJS(
                args={
                    'select': sel,
                    'xr': self['x_rid']['talg'],
                    'xt': self['x_tn']['talg'],
                    'rf': rf,
                    'tf': tf,
                    'talgs': self['talgs'],
                },
                code="""
    const N = talgs[select.value]
    for (let i = 0 ; i < xr.length ; i++) {
       rf.booleans[i] = xr[i] === N
    }
    for (let i = 0 ; i < xt.length ; i++) {
       tf.booleans[i] = xt[i] === N
    }
    rf.change.emit()
    tf.change.emit()
        """,
            ),
        )

        ur.y_range = ul.y_range
        lr.y_range = ll.y_range
        ll.x_range = ul.x_range
        lr.x_range = ur.x_range
        grid = [
            [sel, None],
            [ul, ur],
            [ll, lr],
        ]
        if side:
            select, (upper, lower) = side
            # match the axis placement of the rows beside them
            upper.xaxis[0].axis_label = lower.xaxis[0].axis_label
            upper.above.append(
                upper.below.pop(upper.below.index(upper.xaxis[0]))
            )
            grid[0].append(select)
            grid[1].append(upper)
            grid[2].append(lower)
        fig = bokeh.layouts.gridplot(grid, toolbar_location='above')
        return fig

    def plot_by_target(self, task):
        '''CPU time and memory vs run ID for the selected target'''
        return cu.plot_selection(
            self['tn_rid'],
            title='Target:',
            task=(task, self['talgs']),
            select_by=('tid', self['tns']),
            x_axis=('rid', self['rids'], 'Run ID'),
            sides=('right', 'right'),
            grouped=True,
        )

    def plot_by_rid(self, task):
        '''CPU time and memory vs target for the selected run ID'''
        select, figs = cu.plot_selection(
            self['tn_rid'],
            title='Run ID:',
            task=(task, self['talgs']),
            select_by=('rid', self['rids']),
            x_axis=('tid', self['tns'], 'Target'),
            latest=True,
            grouped=True,
        )
        return bokeh.layouts.column(select, bokeh.layouts.row(figs))

    def view(self, caller: excalibur.Identity, visitor: dawgie.Visitor) -> None:
        '''Show the configutation information'''
        sel = self.task_select()
        # state vectors stored before version 1.2.0 do not have this data
        if self.get('tn_rid', {}).get('talg'):
            fig = bokeh.layouts.column(
                self.plot_resources(sel, side=self.plot_by_target(sel)),
                self.plot_by_rid(sel),
            )
        else:
            fig = self.plot_resources(sel)
        js, div = bokeh.embed.components(fig)
        html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  {bokeh.resources.CDN.render()}
</head>
<body>
  {div}
  {js}
</body>
</html>
"""
        with open("plot.html", "w", encoding="utf-8") as f:
            f.write(html)
        visitor.add_declaration(None, div=div, js=js)
