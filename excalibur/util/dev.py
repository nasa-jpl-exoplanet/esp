'''
GMR: Tools for excalibur dev on mentor
'''

import os
import io
import bokeh
import pickle  # nosec
import dawgie
import logging
import importlib
import matplotlib.pyplot as plt
import excalibur.console.states as cStates

from PIL import Image

log = logging.getLogger(__name__)


class DuckDS:
    '''
    GMR:If it quacks like a duck it is a dawgie ds
    '''

    def __init__(self, alg: dawgie.Algorithm):
        self._alg = alg
        pass

    def update(self):
        for sv in self._alg.state_vectors():
            for k, v in sv.items():
                if not isinstance(v, dawgie.Value):
                    log.critical(
                        '--< %s ["%s"]["%s"] does not extend dawgie.Value >--',
                        self._alg.name(),
                        sv.name(),
                        k,
                    )
                    pass
                pass
            pass
        pass

    def quack(self):
        return 'CI QUACK'

    pass


def envvar(filename: str):
    '''
    GMR:Based on Al's sv_loading.ipynb
    '''
    with open(filename, 'rt', encoding="utf-8") as f:
        for line in f.readlines():
            key, value = (
                line.replace('export ', '')
                .replace('\\\n', '')
                .strip()
                .split('=')
            )
            os.environ[key] = os.path.expandvars(os.path.expanduser(value))
            pass
        pass
    return


def thisenv(repository_root, myenv, mainpipeline=True):
    '''
    GMR:Based on Al's sv_loading.ipynb
    '''
    envvar(os.path.join(repository_root, '.docker/.env'))
    envvar(os.path.join(repository_root, myenv))
    if mainpipeline:
        envvar('/proj/sdp/ops/db-read-access')
    os.environ["LDTK_ROOT"] = '/proj/sdp/data/ldtk'
    # GMR: This code now sits inside excalibur/utils/
    # It means that the following line should have been done from outside already
    # sys.path.append(repository_root)
    # GMR: on the fly imports
    # ConnectionRefusedError: [Errno 111] Connection refused
    import dawgie.db  # pylint: disable=redefined-outer-name,import-outside-toplevel
    import dawgie.context  # pylint: disable=redefined-outer-name,import-outside-toplevel
    import dawgie.security  # pylint: disable=redefined-outer-name,import-outside-toplevel

    dawgie.security.initialize(
        path=os.path.expandvars(
            os.path.expanduser(dawgie.context.guest_public_keys)
        ),
        myname=dawgie.context.ssl_pem_myname,
        myself=os.path.expandvars(
            os.path.expanduser(dawgie.context.ssl_pem_myself)
        ),
        system=dawgie.context.ssl_pem_file,
    )
    _ = dawgie.db.reopen()
    return


def load_sv(nms, trg, rid, xcd, svroot=False):
    '''
    GMR:Returns a database product (SV)
    GMR:A direct call to load_sv will trigger an error because a .excalibur
        is wrongly added in the path somehow somewhere in dawgie.pl.scan
        It does not happen when load_sv is being called by pickle_sv
    [I]:nms:[LIST]:SV name (['transit', 'Spectrum', 'JWST-NIRSPEC-NRS-F290LP-G395H'])
    [I]:trg:[STR]:Host star name ('HAT-P-26')
    [I]:rid:[INT]:Excalibur database runID number (666)
    [I]:xcd:[STR]:Path to excalibur code ('${HOME}/esp/excalibur')
    [OPT]:svroot:[BOOL]:Returns SV root instead of SV[filter]
    '''
    strtask, stralgo, strsv = nms
    # GMR: on the fly imports
    # ConnectionRefusedError: [Errno 111] Connection refused
    import dawgie.pl  # pylint: disable=redefined-outer-name,import-outside-toplevel
    import dawgie.pl.scan  # pylint: disable=redefined-outer-name,import-outside-toplevel

    dawgie.context.ae_base_path = os.path.expandvars(xcd)
    dawgie.context.ae_base_package = 'excalibur'
    dawgie.pl.scan.for_factories(
        dawgie.context.ae_base_path, dawgie.context.ae_base_package
    )
    taskmod = importlib.import_module('excalibur.' + strtask)
    algomod = importlib.import_module('excalibur.' + strtask + '.algorithms')
    algo = getattr(algomod, stralgo)
    alg = algo()
    if 'console' not in strtask:
        for s in alg.state_vectors():
            dawgie.db.connect(
                alg, taskmod.task(strtask, 0, rid, trg), trg
            ).load(dawgie.SV_REF(taskmod.task, alg, s))
            pass
        if svroot:
            out = alg
        else:
            out = alg.sv_as_dict()[strsv]
    else:
        if 'accomplishment' in strsv:
            out = cStates.Accomplished()
        if 'resource' in strsv:
            out = cStates.CpuAndMem()
        out.fill(dawgie.db.metrics(rid))
    return out


def pickle_sv(args, svroot=False, clncrn=False, saveme=None):
    '''
    GMR:Returns either a read pickle or loadSV output
    [I]:args:[LIST]
        trg:[STR]:Host star name ('HAT-P-26')
        nms:[LIST]:SV name (['transit', 'Spectrum', 'JWST-NIRSPEC-NRS-F290LP-G395H'])
        rid:[INT]:Excalibur database runID number (666)
        odr:[STR]:Output directory for saving pickles
        esp:[STR]:ESP code root directory
    [OPT]:svroot:[BOOL]:SV root instead of SV[filter]
    [OPT]:clncrn:[BOOL]:Cleans up pickles before reading/saving them
    [OPT]:saveme:[BOOL]:Writing SV instead of reading it
    '''
    trg, nms, rid, odr, esp = args
    fullname = [trg, str(rid)]
    fullname.extend(nms)
    strname = '.'.join(fullname)
    if svroot:
        mycornichon = odr + strname + '.SV.pkl'
        pass
    else:
        mycornichon = odr + strname + '.pkl'
        pass
    if clncrn:
        if os.path.isfile(mycornichon):
            os.remove(mycornichon)
            pass
        pass
    if saveme is not None:
        with open(mycornichon, 'wb') as f:  # nosec
            pickle.dump(saveme, f, pickle.HIGHEST_PROTOCOL)
            pass
        return saveme
    if os.path.isfile(mycornichon):
        logging.info('>-- FROM CORNICHON %s', strname)
        with open(mycornichon, 'rb') as f:  # nosec
            out = pickle.load(f)  # nosec
            pass
        pass
    else:
        logging.info('>-- FROM DATABASE %s', strname)
        out = load_sv(
            nms, trg, rid, os.path.join(esp, 'excalibur'), svroot=svroot
        )
        with open(mycornichon, 'wb') as f:  # nosec
            logging.info('>-- PICKLING %s', strname)
            pickle.dump(out, f, pickle.HIGHEST_PROTOCOL)
            pass
        pass
    return out


def nospam():
    '''
    GMR:For sanity
    '''
    logging.basicConfig(level=logging.INFO)
    logging.getLogger("arviz").setLevel(logging.CRITICAL)
    logging.getLogger("dawgie").setLevel(logging.CRITICAL)
    logging.getLogger("numexpr").setLevel(logging.CRITICAL)
    logging.getLogger("pytensor").setLevel(logging.CRITICAL)
    return


def planetkeys(inl):
    '''
    GMR:Returns a list of planet letters if they exist in inl
    [I]:inl:[LIST:[str]]
    '''
    return [p for p in map(chr, range(97, 123)) if p in inl]


class TfyfTl:
    '''
    GMR:If it quacks like a dawgie.visitor
    GMR:Even for a table
    GMR:Even for bokeh stuff
    '''

    def __init__(self, htmldir='', htmlname='view.html'):
        '''
        GMR
        '''
        self.clabels = []
        self.htmldir = htmldir
        self.htmlname = htmlname
        pass

    def add_declaration(self, yo: str, div=None, js=None):
        '''
        GMR
        '''
        if (div is not None) and (js is not None):
            jsdiv2html(js, div, filedir=self.htmldir, filename=self.htmlname)
            pass
        log.info('%s', yo)
        pass

    def add_table(self, clabels=None, rows=0):
        '''
        GMR
        '''
        if clabels is None:
            clabels = [''] * rows
        self.clabels = clabels

        class OpenBar:
            '''
            GMR
            '''

            # Heritage code shame:
            class get_cell:  # pylint: disable=invalid-name
                '''
                GMR
                '''

                def __init__(self, a: int, b: int):
                    '''
                    GMR
                    '''
                    self.bs = a + b
                    pass

                def add_primitive(self, happyhour):
                    '''
                    GMR
                    '''
                    log.info('%s', happyhour)
                    pass

                def bull(self, sh, it):
                    '''
                    GMR
                    '''
                    self.bs = sh + it
                    pass

                pass

            def troll(self):
                '''CI'''
                pass

            def gnome(self):
                '''CI'''
                pass

            pass

        return OpenBar()

    def add_image(self, chit: str, chat: str, bff):
        '''
        GMR
        '''
        log.info('%s: %s', chit, chat)
        Image.open(io.BytesIO(bff))
        plt.show()
        pass

    def add_declaration_inline(self, bff, div=None):
        '''
        GMR
        '''
        if div is not None:
            div = None
            pass
        log.info('%s', bff)
        pass

    pass


def jsdiv2html(js, div, filedir='', filename='view.html'):
    '''
    Create a filename from a js and div in filedir/
    '''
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
    if filedir:
        if not os.path.isdir(filedir):
            os.mkdir(filedir)
            pass
        fullname = os.path.join(filedir, filename)
        pass
    else:
        fullname = filename
    with open(fullname, "w", encoding="utf-8") as f:
        f.write(html)
        pass
    return
