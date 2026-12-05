"""Import a SPICE netlist: `import_netlist(path)` -> `Imported`.

The netlist is read by `pycircuit.utilities.spicenetlist` and flattened:
every subcircuit instance expanded in place, its elements and internal
nodes named by the instance path joined with ``:`` -- Xyce's separator,
so a gold column such as ``V(X1:3)`` names the node; never ``.``, which is
pycircuit's hierarchy separator.  SPICE's node ``0`` is ``gnd``.  Each
element is mapped as SPICE defines it:

====  ===============================================================
R     `R`; ``r = 0`` a 0 V source (SPICE's ammeter idiom)
C, L  `C`, `L`; an ``IC=`` only under UIC (SPICE ignores it otherwise)
K     `CoupledInductors`, replacing its two inductors
.ic   under UIC (or NOOP) the transient's starting values; without, the
      operating point solved with those nodes held, released at t = 0
.nodeset  the operating point solved from them (held, then released)
V, I  `VS`, `IS` and the waveform sources, SPICE's defaults filled in
      from ``.tran`` (PULSE's TR and TF a zero or absent one TSTEP, PW
      and PER TSTOP; SIN's FREQ 1/TSTOP; EXP's TAU TSTEP and TD2
      TD1 + TSTEP -- but EXP's zero TD1 kept zero, as Xyce reads it, where
      SPICE3 reads TSTEP: the gold decks were made so -- ngspice scores
      rich3 90-95 against its gold with the delay, 0.01-2.1 without); the
      AC magnitude 0 unless ``AC`` is given; with a
      waveform the DC value is the waveform's (SPICE's transient)
G     `VCCS`, its control pins first
D     `DiodeSpiceHdl`
Q     `GummelPoonNpnHdl` / `GummelPoonPnpHdl`; a substrate node only
      where no substrate junction is asked for (``cjs = 0``)
M     `MosLevel1Hdl` / `MosLevel2Hdl` / `MosLevel3Hdl` and their PMOS twins
      by LEVEL -- their `...GateChargeHdl` variants where SPICE adds Meyer's
      gate capacitance (levels 2 and 3 always, level 1 when TOX is given), the
      charge-conserving gate charge following it: a
      PMOS threshold as its magnitude, KP from UO and TOX where KP is
      not given, PHI 0.6 where neither PHI nor NSUB is given (as SPICE);
      TPG and NSS without effect where VTO is given; a VTO SPICE would
      derive from NSUB computed by level 2, refused by levels 1 and 3
X     flattened
====  ===============================================================

What cannot be mapped is refused: one `SpiceImportError` lists every
occurrence with its file and line (``strict=False``: into `report`
instead, the element left out).  What is read but has no effect here --
an ``OFF`` flag, an option group, a ``.print`` -- goes into `report`, as
does a second element of one flat name (renamed ``name#1``).  A name
with a ``.`` is refused.  The SPICE benchmark plan's stage 2.
"""
import itertools
import re
from array import array
from dataclasses import dataclass

import numpy as np

from pycircuit.circuit import _bulk, elements, elements_hdl
from pycircuit.circuit.circuit import SubCircuit, defaultepar, gnd
from pycircuit.utilities import spicecard, spicenetlist
from pycircuit.utilities.spicecard import SpiceCardError
from pycircuit.utilities.spicenetlist import SpiceNetlistError

#: The permittivity SPICE's level 1 takes for the oxide (mos1temp.c).
EPS_OX = 3.9 * 8.854214871e-12


class SpiceImportError(SpiceNetlistError):
    """What the importer cannot map -- every occurrence, with its file and
    line."""


#: SPICE's name of a device parameter -> the pycircuit class's.
DIODE_PARAMS = {'is': 'IS', 'rs': 'rs', 'n': 'n', 'tt': 'tt', 'cjo': 'cjo', 'cj0': 'cjo',
                'cj': 'cjo', 'vj': 'vj', 'pb': 'vj', 'm': 'm', 'mj': 'm', 'eg': 'eg',
                'xti': 'xti', 'fc': 'fc', 'bv': 'bv', 'ibv': 'ibv', 'kf': 'kf', 'af': 'af',
                'tnom': 'tnom'}
BJT_PARAMS = {'is': 'IS', 'bf': 'bf', 'nf': 'nf', 'vaf': 'vaf', 'va': 'vaf', 'ikf': 'ikf',
              'ik': 'ikf', 'ise': 'ise', 'ne': 'ne', 'br': 'br', 'nr': 'nr', 'var': 'var',
              'vb': 'var', 'ikr': 'ikr', 'isc': 'isc', 'nc': 'nc', 'rb': 'rb', 'rbm': 'rbm',
              're': 're', 'rc': 'rc', 'cje': 'cje', 'vje': 'vje', 'pe': 'vje', 'mje': 'mje',
              'me': 'mje', 'tf': 'tf', 'xtf': 'xtf', 'vtf': 'vtf', 'itf': 'itf', 'cjc': 'cjc',
              'vjc': 'vjc', 'pc': 'vjc', 'mjc': 'mjc', 'mc': 'mjc', 'xcjc': 'xcjc', 'tr': 'tr',
              'fc': 'fc', 'xtb': 'xtb', 'eg': 'eg', 'xti': 'xti', 'kf': 'kf', 'af': 'af',
              'tnom': 'tnom', 'irb': 'irb', 'ptf': 'ptf'}
#: A bipolar card's substrate junction: CJS (or CCS) on selects the
#: 4-terminal class, which takes them (stage 7); off, they are dropped.
BJT_SUBSTRATE = ('cjs', 'ccs', 'vjs', 'ps', 'mjs', 'ms')
MOS1_PARAMS = {'vto': 'vto', 'vt0': 'vto', 'kp': 'kp', 'gamma': 'gamma', 'phi': 'phi',
               'lambda': 'lambd', 'tox': 'tox', 'nsub': 'nsub', 'ld': 'ld', 'cgso': 'cgso',
               'cgdo': 'cgdo', 'cgbo': 'cgbo', 'cbd': 'cbd', 'cbs': 'cbs', 'is': 'IS',
               'pb': 'pb', 'cj': 'cj', 'cjsw': 'cjsw', 'mj': 'mj', 'mjsw': 'mjsw', 'fc': 'fc',
               'js': 'js', 'rd': 'rd', 'rs': 'rs', 'rsh': 'rsh', 'kf': 'kf', 'af': 'af',
               'nlev': 'nlev', 'tnom': 'tnom'}
MOS3_PARAMS = {'vto': 'vto', 'vt0': 'vto', 'kp': 'kp', 'uo': 'u0', 'u0': 'u0', 'gamma': 'gamma',
               'phi': 'phi', 'tox': 'tox', 'nsub': 'nsub', 'xj': 'xj', 'nfs': 'nfs',
               'eta': 'eta', 'delta': 'delta', 'theta': 'theta', 'vmax': 'vmax',
               'kappa': 'kappa', 'ld': 'ld', 'wd': 'wd', 'cgso': 'cgso', 'cgdo': 'cgdo',
               'cgbo': 'cgbo', 'cbd': 'cbd', 'cbs': 'cbs', 'is': 'IS', 'pb': 'pb', 'cj': 'cj',
               'cjsw': 'cjsw', 'mj': 'mj', 'mjsw': 'mjsw', 'fc': 'fc', 'js': 'js', 'rd': 'rd',
               'rs': 'rs', 'rsh': 'rsh', 'kf': 'kf', 'af': 'af', 'nlev': 'nlev',
               'tnom': 'tnom'}
MOS2_PARAMS = {'vto': 'vto', 'vt0': 'vto', 'kp': 'kp', 'uo': 'u0', 'u0': 'u0', 'gamma': 'gamma',
               'phi': 'phi', 'tox': 'tox', 'nsub': 'nsub', 'nss': 'nss', 'tpg': 'tpg',
               'nfs': 'nfs', 'xj': 'xj', 'ld': 'ld', 'ucrit': 'ucrit', 'uexp': 'uexp',
               'utra': 'utra', 'vmax': 'vmax', 'neff': 'neff', 'lambda': 'lambda',
               'delta': 'delta', 'cgso': 'cgso', 'cgdo': 'cgdo', 'cgbo': 'cgbo', 'cbd': 'cbd',
               'cbs': 'cbs', 'is': 'IS', 'pb': 'pb', 'cj': 'cj', 'cjsw': 'cjsw', 'mj': 'mj',
               'mjsw': 'mjsw', 'fc': 'fc', 'js': 'js', 'rd': 'rd', 'rs': 'rs', 'rsh': 'rsh',
               'kf': 'kf', 'af': 'af', 'nlev': 'nlev', 'tnom': 'tnom'}
MOS_INSTANCE = ('l', 'w', 'ad', 'as', 'pd', 'ps', 'nrd', 'nrs')
MOS_CLASSES = {(1, 'nmos'): elements_hdl.MosLevel1Hdl, (1, 'pmos'): elements_hdl.MosLevel1PmosHdl,
               (2, 'nmos'): elements_hdl.MosLevel2Hdl, (2, 'pmos'): elements_hdl.MosLevel2PmosHdl,
               (3, 'nmos'): elements_hdl.MosLevel3Hdl, (3, 'pmos'): elements_hdl.MosLevel3PmosHdl}
#: With the intrinsic gate charge (`elements_hdl._mos_gate_charge`): what a
#: card gets where SPICE adds Meyer's capacitances -- level 3 always, level 1
#: when TOX is given and not zero (`mos1temp.c` sets the oxide capacitance
#: to zero otherwise), level 2 always (TOX defaults to 1e-7).  The SPICE
#: benchmark plan's stage 6.
MOS_CHARGE_CLASSES = {
    (1, 'nmos'): elements_hdl.MosLevel1GateChargeHdl,
    (1, 'pmos'): elements_hdl.MosLevel1PmosGateChargeHdl,
    (2, 'nmos'): elements_hdl.MosLevel2GateChargeHdl,
    (2, 'pmos'): elements_hdl.MosLevel2PmosGateChargeHdl,
    (3, 'nmos'): elements_hdl.MosLevel3GateChargeHdl,
    (3, 'pmos'): elements_hdl.MosLevel3PmosGateChargeHdl}
#: `import_netlist(mos_charge='meyer')`: SPICE's Meyer integration in place of
#: the charge-conserving gate charge -- capacitance-defined currents,
#: conserving nothing, as SPICE's (`elements_hdl._meyer_currents`), for parity
#: with SPICE (Andreas, 2026-10-17).  Levels 2 and 3.
MOS_MEYER_CLASSES = {
    (2, 'nmos'): elements_hdl.MosLevel2MeyerHdl,
    (2, 'pmos'): elements_hdl.MosLevel2PmosMeyerHdl,
    (3, 'nmos'): elements_hdl.MosLevel3MeyerHdl,
    (3, 'pmos'): elements_hdl.MosLevel3PmosMeyerHdl}
_MOS2 = (elements_hdl.MosLevel2Hdl, elements_hdl.MosLevel2PmosHdl,
         elements_hdl.MosLevel2GateChargeHdl, elements_hdl.MosLevel2PmosGateChargeHdl,
         elements_hdl.MosLevel2MeyerHdl, elements_hdl.MosLevel2PmosMeyerHdl)
_MOS3 = (elements_hdl.MosLevel3Hdl, elements_hdl.MosLevel3PmosHdl,
         elements_hdl.MosLevel3GateChargeHdl, elements_hdl.MosLevel3PmosGateChargeHdl,
         elements_hdl.MosLevel3MeyerHdl, elements_hdl.MosLevel3PmosMeyerHdl)

#: A source's waveform: its pycircuit classes (V, I) and its parameters' names.
WAVES = {'pulse': (elements.VPulse, elements.IPulse, ('1', '2', 'td', 'tr', 'tf', 'pw', 'per')),
         'sin': (elements.VSin, elements.ISin, ('o', 'a', 'freq', 'td', 'theta', 'phase')),
         'exp': (elements.VExp, elements.IExp, ('1', '2', 'td1', 'tau1', 'td2', 'tau2')),
         'pwl': (elements.VPWL, elements.IPWL, None)}
_REFUSED_WAVES = ('sffm', 'am', 'pat', 'data', 'sweep')
_SOURCE_WORDS = ('dc', 'ac') + tuple(WAVES) + _REFUSED_WAVES

_KINDS = {'e': 'a voltage-controlled voltage source', 'f': 'a current-controlled current source',
          'h': 'a current-controlled voltage source', 'b': 'a behavioural source',
          's': 'a voltage-controlled switch', 'w': 'a current-controlled switch',
          't': 'a transmission line', 'o': 'a lossy transmission line', 'j': 'a JFET',
          'z': 'a MESFET', 'u': 'a distributed RC line', 'y': 'a Xyce device',
          'n': 'a digital device', 'a': 'a code model', 'p': 'a port'}


@dataclass
class Flat:
    """One element of the flattened netlist: its flat name, its card, the
    subcircuit it is defined in (None: the top level), the instance's
    node map and parameter values."""
    name: str
    card: object
    sub: object
    prefix: str
    ports: dict
    overrides: dict
    mark: object = None             # its top-level card's `Card.mark`

    def node(self, word):
        if word in self.ports:
            return self.ports[word]
        return '0' if word == '0' else self.prefix + word


@dataclass
class Mapped:
    """An element as mapped: its flat name, SPICE kind and flat nodes, the
    pycircuit class and its keyword arguments, and (for a device) the model
    it was given -- what `write_ngspice` writes back; `mark` its Flat's."""
    name: str
    kind: str
    nodes: list
    cls: type
    params: dict
    model: object
    where: object
    mark: object = None


class Imported:
    """An imported netlist (see the module note): `circuit`, the flat
    `SubCircuit`; `elements`, the `Mapped` elements in order; `tran`, the
    `.tran` (``tstep``, ``tstop``, ``tstart``, ``tmax``, ``start`` --
    ``'op'``, ``'uic'`` or ``'noop'``) or None; `ic` and `nodeset`, flat
    node -> volts; `temp`, degrees C or None; `options`, the Transient's
    keywords the options ask for; `report`, what was read without effect
    (and, with ``strict=False``, what was refused); `netlist`, the read
    `spicenetlist.Netlist`; `bulk_read`, per bank kind ('R', 'C', 'I') the
    lines read straight into the banks -- no `Mapped` of their own, so not
    in `elements` (`import_netlist`'s `bulk`)."""

    def __init__(self, netlist):
        self.netlist = netlist
        self.circuit = None
        self.elements = []
        self.tran = None
        self.ic = {}
        self.nodeset = {}
        self.temp = None
        self.options = {}
        self.integrator = None
        self.merged = {}
        self.report = []
        self.bulk_read = {}
        ## SPICE's junction gmin (`CKTgmin`), 1e-12 unless `.options gmin`
        ## sets it: every element that takes `gmin` is built with it
        self.gmin = 1e-12

    def epar(self):
        """The analysis' environment: the netlist's temperature."""
        ep = defaultepar.copy()
        if self.temp is not None:
            ep.T = 273.15 + self.temp
        return ep

    def transient(self, **overrides):
        """The `.tran` as pycircuit's transient: ``(Transient, keyword
        arguments for its solve)``.  The netlist's options, its temperature,
        UIC/NOOP (zeros, plus `.ic`), `.ic` without UIC (the operating point
        with those nodes held), `.nodeset` and TMAX -- SPICE's default where
        the deck gives none (`tmax`) -- become the Transient's keywords; `overrides` replace any of them.  TSTART is not a
        Transient's: the run starts at 0 (slice its result)."""
        from pycircuit.circuit.transient import Transient
        if self.tran is None:
            raise SpiceImportError('this netlist has no .tran')
        kw = dict(self.options)
        kw['epar'] = self.epar()
        if self.integrator is not None:
            kw['integrator'] = self.integrator()
        kw['timestep_max'] = self.tmax()
        if self.tran['start'] in ('uic', 'noop'):
            kw['uic'] = True
        elif self.nodeset:
            kw['nodeset'] = dict(self.nodeset)
        if self.ic:
            ## (under UIC the starting values; without, held while the
            ## operating point is solved -- SPICE's `.ic`)
            kw['ic'] = dict(self.ic)
        kw.update(overrides)
        return (Transient(self.circuit, **kw),
                {'tend': self.tran['tstop'], 'timestep': self.tran['tstep']})

    def tmax(self):
        """The `.tran`'s TMAX, or SPICE's default where it gives none:
        ``min(TSTEP, (TSTOP - TSTART)/50)`` (ngspice's manual).  Andreas,
        2026-10-08: our runs take SPICE's cap as ngspice's do -- the rca
        amplifier passes its gold with it (0.800) and not without (2.31,
        the LTE control alone sampling its 50 MHz sine 25 times a period);
        it costs the 4049 oscillator ~5x the steps."""
        t = self.tran
        return t['tmax'] or min(t['tstep'], (t['tstop'] - t['tstart']) / 50.0)

    def write_ngspice(self, path, probes=None):
        """The flat circuit as an ngspice deck at `path` -- every element
        with its values in full precision and SPICE's spelling, each
        device's model as mapped, the `.tran` and its UIC, `.ic`, the
        temperature and the options mapped, a `.print tran` of `probes`
        (flat nodes, and ``('i', element)`` for a source's current; default
        every node).  Names are made ngspice's (an element's starts with its
        kind; ``:`` becomes ``_``): returns the map from each flat node to
        its name in the deck, and from each current probe to its column in
        ngspice's output (``name#branch``).  A bulk import's banks are
        written from their arrays, after the elements, each element named
        by its kind, ``bank`` and its place (`_bank_lines`); a banked
        element has no current to print.  A source is written as this
        circuit runs it: ngspice reads a zero in a field SPICE defaults as
        "not given" (EXP's zero TD1 as TSTEP), so such a zero is written as
        a value it keeps (`_source_spec`)."""
        nodes = _NameMap()
        lines, models = [f'* {self.netlist.title} -- flat, written by pycircuit', ''], {}
        names = _NameMap()

        def name(m, kind):
            return names(m.name if m.name.startswith(kind) and ':' not in m.name
                         else f'{kind}_{m.name}')

        written = {}
        banks = _bulk.banks(self.circuit) if self.circuit is not None else ()
        for m in self.elements:
            if banks and _bankable(m):
                continue                # (in a bank: written from it)
            n = [nodes(x) for x in m.nodes]
            p = m.params
            written[m.name] = name(m, {elements.R: 'r', elements.C: 'c', elements.L: 'l',
                                       elements.CoupledInductors: 'k', elements.VCCS: 'g'}.get(
                m.cls) or _SOURCE_CLASSES.get(m.cls) or _DEVICE_CLASSES[m.cls][0])
            if m.cls is elements.R:
                lines.append(f'{written[m.name]} {n[0]} {n[1]} {p["r"]!r}')
            elif m.cls in (elements.C, elements.L):
                key = 'c' if m.cls is elements.C else 'L'
                ic = f' ic={p["ic"]!r}' if 'ic' in p else ''
                lines.append(f'{written[m.name]} {n[0]} {n[1]} {p[key]!r}{ic}')
            elif m.cls is elements.CoupledInductors:
                k = written[m.name]
                lines += [f'l{k}_1 {n[0]} {n[1]} {p["L1"]!r}', f'l{k}_2 {n[2]} {n[3]} {p["L2"]!r}',
                          f'{k} l{k}_1 l{k}_2 {p["K"]!r}']
            elif m.cls is elements.VCCS:
                lines.append(f'{written[m.name]} {n[2]} {n[3]} {n[0]} {n[1]} {p["gm"]!r}')
            elif m.cls in _SOURCE_CLASSES:
                lines.append(f'{written[m.name]} {n[0]} {n[1]} ' + _source_spec(m.cls, p))
            elif m.cls in _DEVICE_CLASSES:
                kind, mtype, table, inst = _DEVICE_CLASSES[m.cls]
                card = {k: v for k, v in p.items() if k not in inst and k != 'qpart'}
                if mtype == 'pmos' and 'vto' in card:
                    card['vto'] = -card['vto']
                spec = ' '.join(f'{table.get(k, k)}={v!r}' for k, v in sorted(card.items()))
                if kind == 'm':
                    level = 3 if m.cls in _MOS3 else 2 if m.cls in _MOS2 else 1
                    spec = f'level={level} {spec}'
                key = (mtype, spec)
                if key not in models:
                    models[key] = f'{kind}model{len(models) + 1}'
                ip = ' '.join(f'{inst[k]}={v!r}' for k, v in p.items() if k in inst)
                lines.append(f'{written[m.name]} {" ".join(n)} {models[key]} {ip}'.rstrip())
            else:
                raise SpiceImportError(f'{m.name}: no ngspice form for {m.cls.__name__}')
        for bk in banks:
            lines += _bank_lines(bk, nodes, names.taken)
        lines.append('')
        for (mtype, spec), mname in models.items():
            lines.append(f'.model {mname} {mtype} ({spec})')
        if self.tran is not None:
            t = self.tran
            uic = ' uic' if t['start'] in ('uic', 'noop') else ''
            lines.append(f'.tran {t["tstep"]!r} {t["tstop"]!r} 0 {self.tmax()!r}{uic}')
        if self.ic:
            lines.append('.ic ' + ' '.join(f'v({nodes(k)})={v!r}' for k, v in self.ic.items()))
        if self.temp is not None:
            lines.append(f'.temp {self.temp!r}')
        if 'reltol' in self.options:
            lines.append(f'.options reltol={self.options["reltol"]!r}')
        if self.gmin != 1e-12:
            lines.append(f'.options gmin={self.gmin!r}')
        columns, shown = {}, []
        for pr in (probes if probes is not None else list(nodes.names)):
            if isinstance(pr, tuple):
                if pr[1] not in written:
                    raise SpiceImportError(f'no element {pr[1]} to print the current of')
                columns[pr] = f'{written[pr[1]]}#branch'
                shown.append(f'i({written[pr[1]]})')
            elif pr != '0':
                shown.append(f'v({nodes(pr)})')
        if self.tran is not None and shown:
            lines.append('.print tran')
            for k in range(0, len(shown), 8):
                lines.append('+ ' + ' '.join(shown[k:k + 8]))
        lines.append('.end')
        with open(path, 'w') as fh:
            fh.write('\n'.join(lines) + '\n')
        out = dict(nodes.names)
        out.update(columns)
        return out


class _NameMap:
    """Flat names -> ngspice's: ``:`` -> ``_``, made unique."""

    def __init__(self):
        self.names, self.taken = {}, set()

    def __call__(self, flat):
        if flat not in self.names:
            base = cand = flat.replace(':', '_')
            k = 1
            while cand in self.taken:
                cand, k = f'{base}_{k}', k + 1
            self.names[flat] = cand
            self.taken.add(cand)
        return self.names[flat]


#: The source classes, their SPICE kinds and waveforms' spellings.
_SOURCE_CLASSES = {elements.VS: 'v', elements.IS: 'i'}
for _v, _i, _names in WAVES.values():
    _SOURCE_CLASSES[_v], _SOURCE_CLASSES[_i] = 'v', 'i'


#: EXP's TD1 written for a zero one.  ngspice (SPICE3's `vsrcload.c`:
#: ``coeffs[2] != 0.0 ? coeffs[2] : CKTstep``) reads a zero TD1 as TSTEP and
#: holds the source at V1 that long; this circuit starts it at t = 0, as
#: Xyce does.  At 1e-300 s the source is V1 at t = 0 and ``t - TD1 == t`` at
#: every later time, so ngspice computes this circuit's values to the bit
#: (it sets no breakpoint at an EXP's TD1).  Every other field SPICE defaults
#: when zero (PULSE's TR, TF, PW, PER; SIN's FREQ; EXP's TAU1, TD2, TAU2) the
#: importer has already filled from ``.tran``.
_EXP_ZERO_TD1 = 1e-300


def _source_spec(cls, p):
    pre = 'v' if _SOURCE_CLASSES[cls] == 'v' else 'i'
    out = f'dc {p[pre]!r} ac {p[pre + "ac"]!r}'
    if 'phase' in p and cls in (elements.VS, elements.IS):
        out += f' {p["phase"]!r}'
    elif 'acphase' in p and cls in (elements.VSin, elements.ISin):
        out += f' {p["acphase"]!r}'
    for wave, (v, i, names) in WAVES.items():
        if cls in (v, i):
            vals = p['tvpairs'] if names is None else [
                p[pre + k if k[0] in 'oa12' and len(k) == 1 else k] for k in names]
            if wave == 'exp' and vals[2] == 0.0:
                vals[2] = _EXP_ZERO_TD1
            out += f' {wave}(' + ' '.join(repr(x) for x in vals) + ')'
    return out


def _bank_lines(bk, nodes, taken):
    """A bank's elements as ngspice's lines, in its order: each named by
    its kind, ``bank`` and its place, the prefix lengthened by ``_`` until
    no name in `taken` (the elements' written names) begins with it; its
    ends by `nodes` (ground ``0``); its values in full precision -- a pulse
    current source's DC current, AC value 0 and pulse as `_source_spec`
    writes an element's (its edges as the bank holds them: floored at
    `Pulse.MIN_EDGE`)."""
    pre = bk.kind.lower() + 'bank'
    while any(t.startswith(pre) for t in taken):
        pre += '_'
    ends = ['0' if nd is gnd else nodes(str(nd.name)) for nd in bk.nodes]
    a, b = bk.a.tolist(), bk.b.tolist()
    if bk.kind != 'I':
        return [f'{pre}{e} {ends[a[e]]} {ends[b[e]]} {v!r}'
                for e, v in enumerate(bk.value.tolist())]
    out = []
    for e, (i, w) in enumerate(zip(bk.value.tolist(), bk.wave.tolist())):
        p = dict(zip(_IPULSE_KEYS, [i, 0.0] + w))
        out.append(f'{pre}{e} {ends[a[e]]} {ends[b[e]]} ' + _source_spec(elements.IPulse, p))
    return out


#: A device class: its SPICE kind and model type, its parameters' SPICE
#: names (where not its own), its instance parameters' SPICE names.
_DEVICE_CLASSES = {
    elements_hdl.DiodeSpiceHdl: ('d', 'd', {'IS': 'is'}, {'area': 'area'}),
    elements_hdl.GummelPoonNpnHdl: ('q', 'npn', {'IS': 'is'}, {'area': 'area'}),
    elements_hdl.GummelPoonPnpHdl: ('q', 'pnp', {'IS': 'is'}, {'area': 'area'}),
    elements_hdl.GummelPoonNpn4Hdl: ('q', 'npn', {'IS': 'is'}, {'area': 'area'}),
    elements_hdl.GummelPoonPnp4Hdl: ('q', 'pnp', {'IS': 'is'}, {'area': 'area'}),
}
for (_level, _mtype), _cls in (list(MOS_CLASSES.items()) + list(MOS_CHARGE_CLASSES.items())
                               + list(MOS_MEYER_CLASSES.items())):
    _DEVICE_CLASSES[_cls] = ('m', _mtype, {'IS': 'is', 'lambd': 'lambda', 'u0': 'uo'},
                             {k: k for k in MOS_INSTANCE} | {'asrc': 'as'})


def import_netlist(path, dialect='xyce', strict=True, merge_shorts=False, mos_qpart=1.0,
                   gmin=None, mos_charge='conserving', bulk=None):
    """Read and map the netlist `path` (see the module note).  `dialect`
    (``'xyce'`` or ``'ngspice'``) chooses where the two read a deck
    differently: the option and temperature statements.  `merge_shorts`:
    the nodes a 0 V source joins -- one whose current no `.print` reads --
    made one node and the source left out (a power grid's pads: ibmpg1t's
    unknowns roughly halve); `Imported.merged` maps each node merged away
    to the node it became.  `mos_qpart`: the gate-charge MOSFETs' channel
    split (`elements_hdl._mos_gate_charge`): 1, the default since
    2026-10-10, follows Meyer's capacitances -- what the decks' simulators
    use, and after the bulk-referred depletion better on 10 of the gold
    decks than Ward-Dutton (todd3 passes), worse on gm6 alone; 0 is
    Ward-Dutton, the class's own default; None keeps the class's.  Not a
    SPICE parameter, so `Imported.write_ngspice` leaves it out.  `gmin`:
    SPICE's junction gmin on every element that takes it -- None, the
    deck's `.options gmin` or SPICE's 1e-12; a number overrides both (0, the
    cards' physics alone).  `mos_charge`: the MOSFETs' intrinsic gate
    capacitance -- 'conserving' (the default: the charge-conserving gate
    charge whose capacitances follow Meyer's, `_mos_gate_charge`) or 'meyer'
    (SPICE's own integration of Meyer's capacitances, conserving nothing:
    `MOS_MEYER_CLASSES`, levels 2 and 3), for parity with SPICE.  `bulk`:
    the plain resistors and capacitors (a number their only parameter) and
    the pulse current sources (numbers, no AC value) held as BULK ELEMENTS
    (`_bulk`: one bank of each kind, after every element) rather than an
    element object each -- the IBM power grids' millions; such an element
    has no object of its own to read results by.  None (the default): bulk
    where the file `path` has `BULK_FROM` lines or more.  Under bulk a
    top-level line that is such an element on its own words alone is read
    straight into its bank, with no record (`_Take`; `Imported.bulk_read`
    counts them; the top file's such lines read in C where it can,
    `_bulkread_c`), and with `merge_shorts` a plain 0 V source's line into
    the merge -- the same circuit as reading every line as a record first;
    where that cannot be shown before building (an element name read
    twice, a pulse whose defaults need a `.tran` the netlist lacks, a 0 V
    source whose current a `.print` reads) every line is read as a record,
    and the report says why.  The report
    says how many of each kind the banks hold."""
    if dialect not in ('xyce', 'ngspice'):
        raise ValueError(f'dialect {dialect!r}: xyce or ngspice')
    if mos_charge not in ('conserving', 'meyer'):
        raise ValueError(f"mos_charge {mos_charge!r}: 'conserving' or 'meyer'")
    if bulk is None:
        bulk = _lines(path) >= BULK_FROM
    args = (dialect, strict, merge_shorts, mos_qpart, gmin, mos_charge, bulk)
    if not (bulk and BULK_READ):
        return _Importer(spicenetlist.read(path), *args).run()
    take = _Take(shorts=merge_shorts)
    try:
        return _Importer(spicenetlist.read(path, take), *args, take=take).run()
    except _RecordPath as e:
        why = str(e)
    del take
    out = _Importer(spicenetlist.read(path), *args).run()
    out.report.append(f'{path}: bulk: every line read as a record ({why})')
    return out


#: `import_netlist`'s `bulk=None`: bulk from this many lines of the file
#: (its `.include`s not counted) -- ibmpg1t's 76 940 below, ibmpg2t's
#: 320 613 above
BULK_FROM = 200_000

#: under bulk, the plain lines read straight into the banks (`_Take`);
#: False reads every line as a record first (the same circuit)
BULK_READ = True


def _lines(path):
    """The lines of the file `path` (0 where it cannot be read: the read
    says why)."""
    try:
        with open(path, 'rb') as fh:
            return sum(chunk.count(b'\n') for chunk in iter(lambda: fh.read(1 << 20), b''))
    except OSError:
        return 0


class _RecordPath(Exception):
    """A bulk read whose circuit could differ from the record path's: the
    import is done again with every line a record (its reason)."""


#: `_Take`'s kinds: a line's first letter -> its bank (0 R, 1 C, 2 I)
_TAKE_KIND = {'r': 0, 'c': 1, 'i': 2}

#: `_Take._value`'s mark of a text not yet read
_UNREAD = object()


class _Take:
    """`spicenetlist.read`'s `take` under bulk: a TOP-LEVEL line that
    `map_r`, `map_c` or `source` would make, on its own words alone, into
    an element `_bankable` takes -- ``r name a b number`` (not 0), ``c name
    a b number``, ``i name a b [number] pulse(7 numbers)`` (no AC value, no
    parameter) -- held here as it is read, with no `Card`, `Flat` or
    `Mapped`: per kind (0 R, 1 C, 2 I) its two nodes (lower case,
    interned) and its values (a pulse's seven as written: its zero edges
    are `.tran`'s, filled in when built), and its name's hash.  With
    `shorts` (`merge_shorts`) also a 0 V source, ``v name a b number`` with
    the number 0, which the merge leaves out: its two nodes (`sa`, `sb`)
    and its name's hash (`short_names`), for `_Importer.merge`.  Left to
    the record path: a line holding a character `_items` reads apart (``(
    ) , = { } ' "``), an expression, a parameter, r = 0, a '.' in a name or
    a node, any other form.  `mark()`: the lines of each bank's kind taken
    so far.  A value's text is read once (`_value`): a power grid writes a
    few hundred values millions of times (ibmpg6t: 997 texts).  `read`:
    the top file's lines read in C (`_bulkread_c`) where it can, its takes
    put here as these are; every name then hashed by the C's function
    (`hash_name`: here and in `check`), else by `hash`."""

    _APART = re.compile(r'[(),={}\'"]')

    def __init__(self, shorts=False):
        self.interned = {}
        self.a, self.b = ([], [], []), ([], [], [])
        self.value = (array('d'), array('d'), array('d'))
        self.names = array('q')
        self.zero_edges = False         # a pulse taking an edge from .tran
        self._count = [0, 0, 0]         # the lines of each kind taken
        self._num = {}                  # a value's text -> `_value`'s answer
        self.shorts = shorts
        self.sa, self.sb = [], []
        self.short_names = array('q')
        self.hash_name = hash        # a name's hash (`_bulkread_c.read` sets its own)
        self.cid = None             # by kind the C's held takes' node ids, chunks of (a, b)
        self.cnames = None          # the C's nodes' names by id
        self._keys = None           # `coded`'s keys: (its map, each id's key, the keys' nodes)

    #: `_value` remembers at most this many texts
    NUMBERS_HELD = 1 << 16

    def mark(self):
        return tuple(self._count)

    def materialize(self, k):
        """The C's held takes of kind `k` (`cid`) as names in `a` and `b`,
        after those there: a Python take or a record of that kind comes
        next."""
        get = self.cnames.__getitem__
        for ia, ib in self.cid[k]:
            self.a[k].extend(map(get, ia.tolist()))
            self.b[k].extend(map(get, ib.tolist()))
        self.cid[k].clear()

    def coded(self, k, tr):
        """The bank of kind `k` from the C's held takes alone: `(nodes, a,
        b)` as `_add_banks` makes them from their names mapped by `tr`
        (`_Importer.node_map`) -- the nodes in the order they first come in
        `a` then `b`, the codes their places.  Each id's mapped node a dense
        key (one dict over the 2.4 M ids' nodes, made once a map), the order
        by a stable sort of the keys."""
        if self._keys is None or self._keys[0] is not tr:
            names = self.cnames
            fin = list(map(tr.get, names, names))
            kd = dict.fromkeys(fin)
            kd = dict(zip(kd, range(len(kd))))
            self._keys = (tr, np.fromiter(map(kd.__getitem__, fin), np.int64, len(fin)), list(kd))
        _tr, keys, objs = self._keys
        fa = keys[np.concatenate([ia for ia, _ib in self.cid[k]])]
        fb = keys[np.concatenate([ib for _ia, ib in self.cid[k]])]
        cat = np.concatenate((fa, fb))
        order = np.argsort(cat, kind='stable')
        srt = cat[order]
        first = np.ones(srt.size, bool)
        np.not_equal(srt[1:], srt[:-1], out=first[1:])
        seq = srt[first][np.argsort(order[first], kind='stable')]
        code = np.empty(len(objs), np.int64)
        code[seq] = np.arange(seq.size)
        return [objs[x] for x in seq.tolist()], code[fa], code[fb]

    def read(self, path, title):
        """The netlist's top file `path` read in C (`_bulkread_c.read`):
        its `*COMP` candidates and the lines the C hands back, its takes
        put here -- or None, the Python reads it."""
        from pycircuit.circuit import _bulkread_c
        return _bulkread_c.read(self, path, title)

    def _value(self, raw):
        """The value of the text `raw` (lower case) as `spicecard.number`
        reads it, or None where it is not a number."""
        v = self._num.get(raw, _UNREAD)
        if v is _UNREAD:
            v = spicecard.number(raw) if spicecard._NUMBER.match(raw) is not None else None
            if len(self._num) < self.NUMBERS_HELD:
                self._num[raw] = v
        return v

    def __call__(self, text, head):
        if head[0] == 'v':
            return self.shorts and self._short(text)
        k = _TAKE_KIND.get(head[0])
        if k is None:
            return False
        got = self._pulse(text) if k == 2 else self._plain(text, k)
        if got is None:
            return False
        name, n1, n2, vals = got
        if '.' in name or '.' in n1 or '.' in n2:
            return False
        if k == 2 and 0.0 in vals[3:7]:
            self.zero_edges = True
        if self.cid is not None and self.cid[k]:
            self.materialize(k)     # (the C's takes before this one first)
        self.a[k].append(self.interned.setdefault(n1, n1))
        self.b[k].append(self.interned.setdefault(n2, n2))
        self.value[k].extend(vals)
        self.names.append(self.hash_name(name))
        self._count[k] += 1
        return True

    def _plain(self, text, k):
        """A resistor's or a capacitor's line: (name, a, b, (value,)) or None."""
        if self._APART.search(text) is not None:
            return None
        words = text.split()
        if len(words) != 4:
            return None
        v = self._value(words[3].lower())
        if v is None:
            return None
        if k == 0 and v == 0:
            return None
        return words[0].lower(), words[1].lower(), words[2].lower(), (v,)

    def _short(self, text):
        """A 0 V source's line (``v name a b number``, the number 0): its
        nodes and its name's hash taken, True -- else False."""
        if self._APART.search(text) is not None:
            return False
        words = text.split()
        if len(words) != 4:
            return False
        v = self._value(words[3].lower())
        if v is None or v != 0:
            return False
        name, n1, n2 = (w.lower() for w in words[:3])
        if '.' in name or '.' in n1 or '.' in n2:
            return False
        self.sa.append(self.interned.setdefault(n1, n1))
        self.sb.append(self.interned.setdefault(n2, n2))
        h = self.hash_name(name)
        self.names.append(h)
        self.short_names.append(h)
        return True

    def _pulse(self, text):
        """A pulse current source's line: (name, a, b, its 7 values) or None."""
        if 'pulse' not in text.lower():
            return None
        try:
            words, params = spicenetlist._items(text, None)
        except SpiceCardError:
            return None
        if params or len(words) < 4 or any(w[0] in '{\'"' for w in words[:3]):
            return None
        rest = [w.lower() for w in words[3:]]
        if rest[0] != 'pulse' and self._value(rest[0]) is not None:
            rest = rest[1:]             # a DC value: none beside a waveform
        if len(rest) != 8 or rest[0] != 'pulse':
            return None
        vals = [self._value(w) for w in rest[1:]]
        if any(v is None for v in vals):
            return None
        return words[0].lower(), words[1].lower(), words[2].lower(), vals

    def check(self, names, tran, printed=()):
        """Why the record path's circuit could differ (None: it cannot):
        a pulse taken whose edge is `.tran`'s where there is none (the
        record path refuses it); a 0 V source taken whose current a
        `.print` reads (`printed`: the merge keeps it); an element name
        taken twice, or taken and also a record's (the record path renames
        one -- a 64-bit hash's collision says so too, and costs only the
        record path's time)."""
        if self.zero_edges and tran is None:
            return "a pulse's defaults need a .tran, which this netlist lacks"
        if self.short_names and printed and not set(self.short_names).isdisjoint(
                self.hash_name(n) for n in printed):
            return 'a 0 V source whose current a .print reads'
        h = np.sort(np.frombuffer(self.names, dtype=np.int64))
        if h.size > 1 and bool(np.any(h[1:] == h[:-1])):
            return 'an element name read twice'
        if h.size and names:
            r = np.fromiter((self.hash_name(n) for n in names), np.int64, len(names))
            if bool(np.any(h[np.searchsorted(h, r).clip(0, h.size - 1)] == r)):
                return 'an element name read twice'
        return None


#: a pulse current source's parameters as `source` maps them, in the bank's
#: waveform order after its DC value `i` and its AC value `iac`
_IPULSE_KEYS = ('i', 'iac', 'i1', 'i2', 'td', 'tr', 'tf', 'pw', 'per')


def _bankable(m):
    """'R', 'C' or 'I' where the mapped element `m` can be a BULK element
    (`import_netlist`'s `bulk`): a resistor or capacitor whose one parameter
    is a number; a pulse current source whose parameters are numbers, its AC
    value 0 (a bank holds none); else None."""
    from pycircuit.circuit import elements
    for cls, kind, key in ((elements.R, 'R', 'r'), (elements.C, 'C', 'c')):
        if m.cls is cls and len(m.params) == 1 and type(m.params.get(key)) in (float, int):
            return kind
    if (m.cls is elements.IPulse and len(m.params) == len(_IPULSE_KEYS)
            and all(type(m.params.get(k)) in (float, int) for k in _IPULSE_KEYS)
            and m.params['iac'] == 0):
        return 'I'
    return None


def _add_banks(cir, banks, ready=None):
    """The gathered resistors, capacitors and pulse current sources as banks
    of `cir` (`SubCircuit.add_bank`): their nodes in the order they first
    come.  `ready`: a kind's bank made already (`_Importer.bank_coded`), in
    its place."""
    for kind, (a, b, value, wave) in banks.items():
        if ready and kind in ready:
            nodes, ca, cb, cv, cw = ready[kind]
            if len(cv):
                cir.add_bank(f'bank:{kind}', kind, nodes, ca, cb, cv, cw)
            continue
        if not value:
            continue
        ## (the first occurrence's object kept, as a loop over `a + b` keeps it)
        nodes = list(dict.fromkeys(itertools.chain(a, b)))
        code = dict(zip(nodes, range(len(nodes))))
        cir.add_bank(f'bank:{kind}', kind, nodes, list(map(code.__getitem__, a)),
                     list(map(code.__getitem__, b)), value, wave if kind == 'I' else None)


class _Importer:

    def __init__(self, net, dialect, strict, merge_shorts=False, mos_qpart=None, gmin=None,
                 mos_charge='conserving', bulk=False, take=None):
        self.net = net
        self.bulk = bulk
        self.take = take            # the lines read straight into the banks (`_Take`)
        self.mos_charge = mos_charge
        self.dialect = dialect
        self.strict = strict
        self.merge_shorts = merge_shorts
        self.mos_qpart = mos_qpart
        self.gmin = gmin
        self.out = Imported(net)
        self.errors = []
        self.inductors = {}         # flat name -> [Mapped, coupled by]
        self.couplings = []         # (Flat, flat L names, k)
        self.model_values = {}      # (model, instance parameters) -> values
        self.names = set()          # the flat element names taken

    ## -- reporting ----------------------------------------------------------

    def refuse(self, where, what):
        self.errors.append(f'{where}: {what}')

    def note(self, where, what):
        self.out.report.append(f'{where}: {what}')

    ## -- values -------------------------------------------------------------

    def value(self, raw, f):
        """A value of `f`'s card: a number, or an expression in the scope
        it is defined in, with the instance's parameters."""
        if spicecard._NUMBER.match(raw):
            return spicecard.number(raw)
        scope = f.sub.scope if f.sub is not None else self.net.deck.global_scope
        return self.net.deck.evaluate(raw, scope, **f.overrides)

    @staticmethod
    def is_value(word):
        return word[0] in "{'\"" or spicecard._NUMBER.match(word) is not None

    ## -- the run -------------------------------------------------------------

    def run(self):
        self.analyses()
        self.temperature()
        self.option_groups()
        if self.gmin is not None:
            self.out.gmin = float(self.gmin)
        for f in self.flatten():
            try:
                self.element(f)
            except SpiceCardError as e:
                self.refuse(f.card.where, f'{f.name}: {e}')
        self.couple()
        if self.take is not None:
            why = self.take.check(self.names, self.out.tran, self.printed_currents())
            if why is not None:
                raise _RecordPath(why)
        self.initial_conditions()
        if self.merge_shorts:
            self.merge()
        for what, where in self.net.unsupported:
            self.note(where, f'{what}: not read')
        for d in self.net.prints:
            self.note(d.where, f'.print {" ".join(d.words)}: not mapped (the probes are '
                               'the caller\'s)')
        if self.errors:
            if self.strict:
                raise SpiceImportError('this netlist cannot be imported:\n  '
                                       + '\n  '.join(self.errors))
            self.out.report = self.errors + self.out.report
        self.out.circuit = self.build()
        self.unholdable()
        return self.out

    def printed_currents(self):
        """The element names whose current a `.print` reads (``i(name)``),
        lower case."""
        read = set()
        for d in self.net.prints:
            for w in d.words:
                read.update(m.lower() for m in re.findall(r'[iI]\(\s*([^,()\s]+)', w))
        return read

    def merge(self):
        """`merge_shorts` (see `import_netlist`): union-find over the 0 V
        sources no `.print` reads -- the records' and those the bulk read
        took (`_Take.sa`, `sb`) -- the least name of each class, ground
        first, its representative (whatever the order of the unions);
        refused where a merge would short a source left in."""
        read = self.printed_currents()
        parent = {}

        def find(n):
            while parent.get(n, n) != n:
                n = parent[n]
            return n

        shorts = [m for m in self.out.elements
                  if m.cls is elements.VS and m.params.get('v') == 0.0
                  and not m.params.get('vac') and not m.params.get('phase')
                  and m.name not in read]
        taken = 0
        pairs = [m.nodes for m in shorts]
        if self.take is not None:
            taken = len(self.take.sa)
            pairs += zip(self.take.sa, self.take.sb)
        for p, q in pairs:
            a, b = find(p), find(q)
            if a != b:
                keep, gone = (a, b) if a == '0' or (b != '0' and a < b) else (b, a)
                parent[gone] = keep
        if self.take is not None:
            self.take.sa.clear()
            self.take.sb.clear()
        dropped = {id(m) for m in shorts}
        self.out.elements = [m for m in self.out.elements if id(m) not in dropped]
        merged = {n: find(n) for n in parent}
        for m in self.out.elements:
            m.nodes = [merged.get(n, n) for n in m.nodes]
            if m.cls is elements.VS and m.nodes[0] == m.nodes[1]:
                self.refuse(m.where, f'{m.name}: merge_shorts would short this source')
        for target in (self.out.ic, self.out.nodeset):
            for n in list(target):
                if n in merged:
                    target.setdefault(merged[n], target.pop(n))
        self.out.merged = merged
        self.note(self.net.files[0], f'merge_shorts: {len(shorts) + taken} 0 V sources left out, '
                                     f'{len(merged)} nodes merged')

    def unholdable(self):
        """An `.ic` (without UIC) or a `.nodeset` on a node a voltage source
        or an inductor holds at DC has no effect in SPICE (the source wins):
        left out, and said.  (`.nodeset` since 2026-10-10: hussamp's
        `.NODESET V(1)=5` on its supply was refused by DC's hold, and the
        deck then passes its gold.)"""
        tran = self.out.tran
        if tran is None or tran['start'] != 'op':
            return
        ## (none given: no set of every node's name -- 1.5 M on ibmpg6t, a
        ## transient spike on the import's peak)
        if not (self.out.ic or self.out.nodeset):
            return
        from pycircuit.circuit.dcanalysis import DC
        names = {str(n.name) for n in self.out.circuit.nodes}
        if 'gnd' not in names:
            return
        for what, target, where in (('.ic', self.out.ic, self.net.ic_where),
                                    ('.nodeset', self.out.nodeset, self.net.nodeset_where)):
            ## (with strict=False a refused element can take a node with it)
            held = {n: v for n, v in target.items() if n in names}
            if not held:
                continue
            for node in DC(self.out.circuit, epar=self.out.epar()).unholdable(held):
                del target[node]
                self.note(where, f'{what} v({node}): a voltage source or an inductor '
                                 'holds the node at DC -- no effect, as in SPICE '
                                 '(the source wins)')

    def build(self):
        cir = SubCircuit()
        banks = ({k: ([], [], array('d'), array('d')) for k in 'RCI'} if self.bulk else None)
        done = [0, 0, 0]            # the lines of each kind `take` held, already banked
        for m in self.out.elements:
            nodes = [gnd if n == '0' else n for n in m.nodes]
            params = m.params
            kind = _bankable(m) if banks is not None else None
            if kind is not None:
                if self.take is not None and m.mark is not None:
                    ## (the lines read before this one's card first: file order)
                    k = 'RCI'.index(kind)
                    self.bank_taken(banks, k, m.mark[k], done)
                g = banks[kind]
                g[0].append(nodes[0])
                g[1].append(nodes[1])
                if kind == 'I':
                    g[2].append(params['i'])
                    g[3].extend([params[k] for k in _IPULSE_KEYS[2:]])
                else:
                    g[2].append(params['r' if kind == 'R' else 'c'])
                continue
            if 'gmin' not in params and any(p.name == 'gmin'
                                            for p in getattr(m.cls, 'instparams', ())):
                params = {**params, 'gmin': self.out.gmin}
            cir[m.name] = m.cls(*nodes, **params)
        if banks is None:
            return cir
        ready = {}
        if self.take is not None:
            take = self.take
            self.out.bulk_read = dict(zip('RCI', take._count))
            for k in range(3):
                if take.cid is not None and take.cid[k] and not take.a[k] and not banks['RCI'[k]][0]:
                    ready['RCI'[k]] = self.bank_coded(k)
                    continue
                if take.cid is not None and take.cid[k]:
                    take.materialize(k)
                self.bank_taken(banks, k, len(take.a[k]), done)
                take.a[k].clear()
                take.b[k].clear()
            if take.cid is not None:
                take.cid, take.cnames, take._keys = ([], [], []), None, None
        _add_banks(cir, banks, ready)
        counts = [len(ready[k][3]) if k in ready else len(banks[k][2]) for k in 'RCI']
        if any(counts):
            self.note(self.net.files[0], 'bulk: {} resistors, {} capacitors, {} pulse current '
                                         'sources held as banks, no element each'.format(*counts))
        return cir

    def bank_coded(self, k):
        """The bank of kind `k` whose every element the C took (no record of
        its kind, no Python take): `(nodes, a, b, value, wave)` for
        `add_bank` -- the nodes and codes from the ids (`_Take.coded`), the
        values as `bank_taken` makes them."""
        take = self.take
        nodes, a, b = take.coded(k, self.node_map())
        if k < 2:
            return nodes, a, b, take.value[k], None
        g = ([], [], array('d'), array('d'))
        self.pulses_taken(g, 0, take._count[2])
        return nodes, a, b, g[2], g[3]

    def bank_taken(self, banks, k, upto, done):
        """The lines of kind `k` (0 R, 1 C, 2 I) `take` held, from the
        first not yet banked to `upto`, into `banks` as `build` banks a
        record's element: their nodes through `merged`, ``0`` the ground; a
        pulse's DC current 0.0 and its zero edges `.tran`'s (TSTEP for tr
        and tf, TSTOP for pw and per: `waveform`'s)."""
        take = self.take
        if take.cid is not None and take.cid[k]:
            take.materialize(k)     # (a record of this kind: the C's takes as names)
        lo = done[k]
        if upto <= lo:
            return
        g, tr = banks['RCI'[k]], self.node_map()
        for side, src in ((g[0], take.a[k]), (g[1], take.b[k])):
            part = src[lo:upto]
            side.extend(map(tr.get, part, part))
        if k < 2:
            g[2].extend(take.value[k][lo:upto])
        else:
            self.pulses_taken(g, lo, upto)
        done[k] = upto

    def node_map(self):
        """`bank_taken`'s map of a taken node's name: `merged`'s, then ``0``
        the ground (`gnd`) -- a name it lacks is its own -- made once a
        build."""
        merged = self.out.merged
        held = self.__dict__.get('_node_map')
        if held is None or held[0] is not merged:
            tr = {x: (gnd if v == '0' else v) for x, v in (merged or {}).items()}
            tr.setdefault('0', gnd)
            held = self._node_map = (merged, tr)
        return held[1]

    #: `pulses_taken`'s rows at a time
    PULSE_ROWS = 65536

    def pulses_taken(self, g, lo, upto):
        """The pulse sources `take` held, `lo` to `upto`, into the bank `g`:
        each one's DC current 0.0, its pulse as written but a zero edge
        `.tran`'s (`tr or tstep`: 0.0 and -0.0 replaced, a NaN kept; `.tran`
        read only for a zero), `PULSE_ROWS` at a time."""
        w, tran = np.frombuffer(self.take.value[2], np.float64), self.out.tran
        for r0 in range(lo, upto, self.PULSE_ROWS):
            r1 = min(upto, r0 + self.PULSE_ROWS)
            rows = w[7 * r0:7 * r1].reshape(-1, 7).copy()
            for col, key in ((3, 'tstep'), (4, 'tstep'), (5, 'tstop'), (6, 'tstop')):
                zero = rows[:, col] == 0
                if zero.any():
                    rows[zero, col] = tran[key]
            g[2].frombytes(bytes(8 * (r1 - r0)))
            g[3].frombytes(rows.tobytes())

    def add(self, f, kind, nodes, cls, params, model=None):
        for n in [f.name] + nodes:
            if '.' in n:
                raise SpiceImportError(f'the name {n!r}: a "." is pycircuit\'s hierarchy '
                                       'separator')
        name, k = f.name, 1
        while name in self.names:
            name, k = f'{f.name}#{k}', k + 1
        if name != f.name:
            self.note(f.card.where, f'{f.name}: a second element of that name, renamed {name}')
        self.names.add(name)
        m = Mapped(name, kind, nodes, cls, params, model, f.card.where, f.mark)
        self.out.elements.append(m)
        return m

    ## -- flattening -----------------------------------------------------------

    def flatten(self):
        """Every element of the netlist, subcircuit instances expanded."""
        out = []

        def walk(cards, sub, prefix, ports, overrides, depth, mark=None):
            for card in cards:
                ## (a subcircuit's elements are placed by their instance's card)
                at = card.mark if sub is None else mark
                if card.kind != 'x':
                    out.append(Flat(prefix + card.name, card, sub, prefix, ports, overrides, at))
                    continue
                f = Flat(prefix + card.name, card, sub, prefix, ports, overrides, at)
                words = [w for w in card.words if w != 'params:']
                if not words:
                    self.refuse(card.where, f'{f.name}: names no subcircuit')
                    continue
                s = self.net.subckts.get(words[-1])
                if s is None:
                    self.refuse(card.where, f'{f.name}: no subcircuit {words[-1]}')
                    continue
                nodes = words[:-1]
                if len(nodes) != len(s.ports):
                    self.refuse(card.where, f'{f.name}: {len(nodes)} nodes for {s.name}\'s '
                                            f'{len(s.ports)} ports')
                    continue
                if depth > 64:
                    self.refuse(card.where, f'{f.name}: subcircuits nested past 64 (recursive?)')
                    continue
                try:
                    inst = {k: self.value(v, f) for k, v in card.params.items()}
                except SpiceCardError as e:
                    self.refuse(card.where, f'{f.name}: {e}')
                    continue
                walk(s.cards, s, f.name + ':', {p: f.node(n) for p, n in zip(s.ports, nodes)},
                     inst, depth + 1, at)

        walk(self.net.cards, None, '', {}, {}, 0)
        return out

    ## -- analyses, temperature, options -----------------------------------

    def analyses(self):
        trans = [d for d in self.net.analyses if d.name == 'tran']
        for d in self.net.analyses:
            if d.name not in ('tran', 'op'):
                self.note(d.where, f'.{d.name}: not mapped')
        if len(trans) > 1:
            self.refuse(trans[1].where, 'a second .tran')
        if not trans:
            return
        d = trans[0]
        words = list(d.words)
        start = 'op'
        if words and words[-1] in ('uic', 'noop'):
            start = words.pop()
        try:
            nums = [spicecard.number(w) if spicecard._NUMBER.match(w)
                    else self.net.deck.evaluate(w) for w in words]
        except SpiceCardError as e:
            self.refuse(d.where, f'.tran: {e}')
            return
        if not 2 <= len(nums) <= 4 or d.params:
            self.refuse(d.where, f'.tran {" ".join(d.words)}: TSTEP TSTOP [TSTART [TMAX]] '
                                 '[UIC|NOOP]')
            return
        nums += [0.0] * (4 - len(nums))
        self.out.tran = {'tstep': nums[0], 'tstop': nums[1], 'tstart': nums[2],
                         'tmax': nums[3], 'start': start}
        if nums[2]:
            self.note(d.where, f'.tran TSTART {nums[2]:g}: the run starts at 0 (slice it)')

    def temperature(self):
        temps = []
        for d in self.net.temps:
            temps += [(w, d.where) for w in d.words]
        for d in self.net.options:
            if ('temp' in d.params and (self.dialect == 'ngspice'
                                        or d.words[:1] == ['device'])):
                temps.append((d.params['temp'], d.where))
        if len(temps) > 1:
            self.refuse(temps[1][1], 'a second temperature (a sweep)')
        elif temps:
            self.out.temp = self.net.deck.evaluate(temps[0][0])

    def option_groups(self):
        """Xyce's ``.options timeint reltol= method=`` (ngspice's ungrouped
        ``.options reltol= method=``) become the Transient's; every other
        option is reported and left."""
        from pycircuit.circuit import integrator
        methods = {'gear': integrator.Gear2Integrator, 'bdf': integrator.Gear2Integrator,
                   'trap': integrator.TrapezoidalIntegrator,
                   'trapezoidal': integrator.TrapezoidalIntegrator,
                   'euler': integrator.EulerIntegrator, 'be': integrator.EulerIntegrator}
        for d in self.net.options:
            if self.dialect == 'xyce':
                group = d.words[0] if d.words else ''
                if group == 'device' and set(d.params) <= {'temp', 'gmin'}:
                    if 'gmin' in d.params:
                        self.out.gmin = spicecard.number(d.params['gmin'])
                    continue
                read = group == 'timeint'
            else:
                group, read = '', True
            for k, v in d.params.items():
                if k == 'gmin' and (self.dialect != 'xyce' or group == 'device'):
                    ## (ngspice's `.options gmin=`, Xyce's `.options device gmin=`)
                    self.out.gmin = spicecard.number(v)
                elif read and k == 'reltol':
                    self.out.options['reltol'] = spicecard.number(v)
                elif read and k == 'method' and v.lower() in methods:
                    self.out.integrator = methods[v.lower()]
                elif not (self.dialect == 'ngspice' and k == 'temp'):
                    self.note(d.where, f'.options {group + " " if group else ""}{k}={v}: '
                                       'not mapped')

    def initial_conditions(self):
        tran = self.out.tran
        for target, src, what in ((self.out.ic, self.net.ic, '.ic'),
                                  (self.out.nodeset, self.net.nodeset, '.nodeset')):
            for node, raw in src.items():
                try:
                    target[node] = self.net.deck.evaluate(raw)
                except SpiceCardError as e:
                    self.refuse(getattr(self.net, what[1:] + '_where'), f'{what} v({node}): {e}')
        if '0' in self.out.ic or '0' in self.out.nodeset:
            self.refuse(self.net.ic_where or self.net.nodeset_where,
                        'an .ic or .nodeset on the ground node')
        if self.net.nodeset and tran is not None and tran['start'] != 'op':
            self.note(self.net.nodeset_where, '.nodeset ignored under UIC (no operating '
                                              'point is solved)')

    ## -- elements -------------------------------------------------------------

    def element(self, f):
        kind = f.card.kind
        handler = getattr(self, 'map_' + kind, None)
        if handler is None:
            what = _KINDS.get(kind, f'an element of kind {kind!r}')
            self.refuse(f.card.where, f'{f.name}: {what} is not supported')
            return
        handler(f)

    def two_nodes(self, f):
        if len(f.card.words) < 2:
            raise SpiceImportError('two nodes needed')
        return [f.node(w) for w in f.card.words[:2]]

    def single_value(self, f, key):
        """A two-terminal's value: positional or ``key=``; any other
        parameter refused."""
        c = f.card
        params = dict(c.params)
        rest = c.words[2:]
        if key in params and not rest:
            raw = params.pop(key)
        elif len(rest) == 1 and key not in params:
            raw = rest[0]
        else:
            raise SpiceImportError(f'one value expected, read {" ".join(rest)!r} '
                                   f'{sorted(params)}')
        return self.value(raw, f), params

    def map_r(self, f):
        nodes = self.two_nodes(f)
        r, params = self.single_value(f, 'r')
        if params:
            raise SpiceImportError(f'resistor parameters {sorted(params)} are not supported')
        if r == 0:
            self.note(f.card.where, f'{f.name}: r = 0, a 0 V source')
            self.add(f, 'r', nodes, elements.VS, {'v': 0.0, 'vac': 0.0})
        else:
            self.add(f, 'r', nodes, elements.R, {'r': r})

    def _ic(self, f, params, kw):
        ic = params.pop('ic', None)
        if ic is None:
            return
        if self.out.tran is not None and self.out.tran['start'] in ('uic', 'noop'):
            kw['ic'] = self.value(ic, f)
        else:
            self.note(f.card.where, f'{f.name}: IC= ignored without UIC (as SPICE)')

    def map_c(self, f):
        nodes = self.two_nodes(f)
        c, params = self.single_value(f, 'c')
        kw = {'c': c}
        self._ic(f, params, kw)
        if params:
            raise SpiceImportError(f'capacitor parameters {sorted(params)} are not supported')
        self.add(f, 'c', nodes, elements.C, kw)

    def map_l(self, f):
        nodes = self.two_nodes(f)
        ind, params = self.single_value(f, 'l')
        kw = {'L': ind}
        self._ic(f, params, kw)
        if params:
            raise SpiceImportError(f'inductor parameters {sorted(params)} are not supported')
        self.inductors[f.name] = [self.add(f, 'l', nodes, elements.L, kw), None]

    def map_k(self, f):
        c = f.card
        if len(c.words) != 3 or c.params:
            raise SpiceImportError('K L1 L2 coupling expected')
        self.couplings.append((f, [f.prefix + w for w in c.words[:2]],
                               self.value(c.words[2], f)))

    def couple(self):
        for f, names, k in self.couplings:
            pair = []
            for n in names:
                rec = self.inductors.get(n)
                if rec is None:
                    self.refuse(f.card.where, f'{f.name}: no inductor {n}')
                elif rec[1] is not None:
                    self.refuse(f.card.where, f'{f.name}: {n} is coupled by {rec[1]} already '
                                              '(a coupling of three inductors)')
                else:
                    pair.append(rec)
            if len(pair) != 2:
                continue
            (a, _), (b, _) = pair
            if 'ic' in a.params or 'ic' in b.params:
                self.refuse(f.card.where, f'{f.name}: a coupled inductor\'s IC= is not supported')
                continue
            for rec in pair:
                rec[1] = f.name
                self.out.elements.remove(rec[0])
                self.names.discard(rec[0].name)
            self.add(f, 'k', a.nodes + b.nodes, elements.CoupledInductors,
                     {'L1': a.params['L'], 'L2': b.params['L'], 'K': k})

    def map_v(self, f):
        self.source(f, 0)

    def map_i(self, f):
        self.source(f, 1)

    def source(self, f, which):
        c = f.card
        nodes = self.two_nodes(f)
        if c.params:
            raise SpiceImportError(f'source parameters {sorted(c.params)} are not supported')
        words, i = c.words[2:], 0
        dc, ac, acphase, wave, args = None, None, 0.0, None, []
        while i < len(words):
            w = words[i]
            if w == 'dc' and i + 1 < len(words) and self.is_value(words[i + 1]):
                dc, i = self.value(words[i + 1], f), i + 2
            elif w == 'ac':
                ac, i = 1.0, i + 1
                if i < len(words) and self.is_value(words[i]):
                    ac, i = self.value(words[i], f), i + 1
                    if i < len(words) and self.is_value(words[i]):
                        acphase, i = self.value(words[i], f), i + 1
            elif w in WAVES and wave is None:
                wave, i = w, i + 1
                while i < len(words) and self.is_value(words[i]):
                    args.append(self.value(words[i], f))
                    i += 1
            elif w in _REFUSED_WAVES:
                raise SpiceImportError(f'a {w.upper()} waveform is not supported')
            elif self.is_value(w) and dc is None and wave is None:
                dc, i = self.value(w, f), i + 1
            else:
                raise SpiceImportError(f'cannot read {w!r}')
        pre = 'vi'[which]
        kw = {pre: 0.0 if wave else (dc or 0.0), pre + 'ac': ac or 0.0}
        if acphase:
            ## (a sine source's AC phase is `acphase`: its `phase` is SIN's)
            kw['acphase' if wave == 'sin' else 'phase'] = acphase
        if wave is None:
            self.add(f, c.kind, nodes, (elements.VS, elements.IS)[which], kw)
            return
        classes = WAVES[wave]
        if wave == 'pwl':
            if len(args) < 2 or len(args) % 2:
                raise SpiceImportError('PWL needs time-value pairs')
            kw['tvpairs'] = args
        else:
            kw.update(self.waveform(wave, args, pre))
        self.add(f, c.kind, nodes, classes[which], kw)

    def waveform(self, wave, args, pre):
        """`wave`'s parameters, SPICE's defaults filled in from `.tran`."""
        names = WAVES[wave][2]
        if not 2 <= len(args) <= len(names):
            raise SpiceImportError(f'{wave.upper()} takes 2 to {len(names)} values')
        a = args + [0.0] * (len(names) - len(args))
        tran = self.out.tran
        needs = {'pulse': len(args) < 7 or 0.0 in args[3:7], 'sin': len(args) < 3 or a[2] == 0,
                 'exp': len(args) < 6 or 0.0 in (a[3], a[5]) or a[4] == 0}[wave]
        if needs and tran is None:
            raise SpiceImportError(f'{wave.upper()}\'s defaults come from .tran, which this '
                                   'netlist lacks')
        if wave == 'pulse':
            v1, v2, td, tr, tf, pw, per = a
            out = {'td': td, 'tr': tr or tran['tstep'], 'tf': tf or tran['tstep'],
                   'pw': pw or tran['tstop'], 'per': per or tran['tstop']}
            out[pre + '1'], out[pre + '2'] = v1, v2
        elif wave == 'sin':
            vo, va, freq, td, theta, phase = a
            out = {'freq': freq or 1.0 / tran['tstop'], 'td': td, 'theta': theta, 'phase': phase}
            out[pre + 'o'], out[pre + 'a'] = vo, va
        else:
            v1, v2, td1, tau1, td2, tau2 = a
            step = tran['tstep'] if tran else 0.0
            out = {'td1': td1, 'tau1': tau1 or step, 'td2': td2 or td1 + step,
                   'tau2': tau2 or step}
            out[pre + '1'], out[pre + '2'] = v1, v2
        return out

    def map_g(self, f):
        c = f.card
        if len(c.words) != 5 or c.params:
            raise SpiceImportError('G n+ n- nc+ nc- gm expected (a VALUE or POLY form is '
                                   'not supported)')
        n = [f.node(w) for w in c.words[:4]]
        self.add(f, 'g', [n[2], n[3], n[0], n[1]], elements.VCCS,
                 {'gm': self.value(c.words[4], f)})

    ## -- devices ------------------------------------------------------------

    def model(self, f, name, types):
        m = self.net.model(name, f.sub)
        if m is None:
            raise SpiceImportError(f'no model {name}')
        if m.type not in types:
            raise SpiceImportError(f'model {name} is a {m.type}, not a {" or ".join(types)}')
        key = (id(m), tuple(sorted(f.overrides.items())))
        if key not in self.model_values:
            try:
                self.model_values[key] = self.net.deck.values(m, **f.overrides)
            except SpiceCardError as e:
                raise SpiceImportError(f'model {name}: {e}') from e
        return m, dict(self.model_values[key])

    @staticmethod
    def level(values, name):
        level = values.pop('level', 1.0)
        if level != int(level):
            raise SpiceImportError(f'model {name}: LEVEL {level:g}')
        return int(level)

    @staticmethod
    def translate(values, table, name, device):
        out, left = {}, {}
        for k, v in values.items():
            if k not in table:
                left[k] = v
            elif table[k] in out:
                raise SpiceImportError(f'model {name}: {table[k]} given twice (as {k} too)')
            else:
                out[table[k]] = v
        if left:
            raise SpiceImportError(f'model {name}: {", ".join(sorted(left))} not supported by '
                                   f'{device}')
        return out

    def instance(self, f, words, allowed):
        """An instance's positional area and its ``name=value`` parameters
        (`allowed`); ``off`` is reported (it steers only SPICE's operating
        point search), anything else refused."""
        c = f.card
        rest = [w for w in words if w != 'off']
        if len(rest) != len(words):
            self.note(c.where, f'{f.name}: OFF ignored (an operating point hint)')
        params = dict(c.params)
        if 'm' in params and self.value(params['m'], f) == 1:
            params.pop('m')
        out = {}
        for k in list(params):
            if k in allowed:
                out[k] = self.value(params.pop(k), f)
        if 'ic' in params:
            self.note(c.where, f'{f.name}: IC= ignored (device initial conditions are not '
                               'supported)')
            params.pop('ic')
        if params:
            raise SpiceImportError(f'instance parameters {sorted(params)} are not supported')
        if len(rest) > 1 or (rest and not self.is_value(rest[0])):
            raise SpiceImportError(f'cannot read {" ".join(rest)!r}')
        if rest:
            if 'area' in out:
                raise SpiceImportError('an area given twice')
            out['area'] = self.value(rest[0], f)
        return out

    def map_d(self, f):
        c = f.card
        if len(c.words) < 3:
            raise SpiceImportError('D n+ n- model expected')
        nodes = self.two_nodes(f)
        m, values = self.model(f, c.words[2], ('d',))
        if self.level(values, m.name) != 1:
            raise SpiceImportError(f'model {m.name}: only diode LEVEL 1 is supported')
        kw = self.translate(values, DIODE_PARAMS, m.name, 'DiodeSpiceHdl')
        kw.update(self.instance(f, c.words[3:], ('area',)))
        self.add(f, 'd', nodes, elements_hdl.DiodeSpiceHdl, kw, model=m)

    def map_q(self, f):
        c = f.card
        w = c.words
        nn = next((k for k in (3, 4) if len(w) > k and self.net.model(w[k], f.sub) is not None),
                  None)
        if nn is None:
            raise SpiceImportError('Q c b e [s] model expected (no model found)')
        m, values = self.model(f, w[nn], ('npn', 'pnp'))
        if self.level(values, m.name) != 1:
            raise SpiceImportError(f'model {m.name}: only bipolar LEVEL 1 (Gummel-Poon) is '
                                   'supported')
        sub = {k: values.pop(k) for k in BJT_SUBSTRATE if k in values}
        subs = values.pop('subs', None)
        kw = self.translate(values, BJT_PARAMS, m.name, 'GummelPoonHdl')
        kw.update(self.instance(f, w[nn + 1:], ('area',)))
        cjs = sub.get('cjs', sub.get('ccs', 0.0))
        if cjs:
            ## THE SUBSTRATE JUNCTION (the SPICE benchmark plan's stage 7):
            ## the 4-terminal class, on the line's substrate node or, on a
            ## 3-node line, ground (SPICE's default).  Vertical (on the
            ## collector) unless the card says SUBS or the dialect's default
            ## is lateral: Xyce's, whose gold the suite scores against, is
            ## vertical; ngspice makes a p-n-p lateral (`bjtsetup.c`).
            kw.update(cjs=cjs, **{name: sub[k] for k, name in (
                ('vjs', 'vjs'), ('ps', 'vjs'), ('mjs', 'mjs'), ('ms', 'mjs')) if k in sub})
            if subs is None:
                subs = -1.0 if (self.dialect == 'ngspice' and m.type == 'pnp') else 1.0
            kw['subs'] = 1.0 if subs >= 0 else -1.0
            cls = (elements_hdl.GummelPoonNpn4Hdl if m.type == 'npn'
                   else elements_hdl.GummelPoonPnp4Hdl)
            nodes = [f.node(x) for x in w[:3]] + [f.node(w[3]) if nn == 4 else f.node('0')]
            self.add(f, 'q', nodes, cls, kw, model=m)
            return
        cls = elements_hdl.GummelPoonNpnHdl if m.type == 'npn' else elements_hdl.GummelPoonPnpHdl
        if nn == 4:
            self.note(c.where, f'{f.name}: the substrate node {w[3]} is left unconnected '
                               '(no substrate junction)')
        self.add(f, 'q', [f.node(x) for x in w[:3]], cls, kw, model=m)

    def map_m(self, f):
        c = f.card
        w = c.words
        if len(w) < 5:
            raise SpiceImportError('M d g s b model expected')
        m, values = self.model(f, w[4], ('nmos', 'pmos'))
        level = self.level(values, m.name)
        cls = MOS_CLASSES.get((level, m.type))
        if cls is None:
            raise SpiceImportError(f'model {m.name}: MOS LEVEL {level} is not supported')
        if level in (2, 3) or values.get('tox', 0.0) != 0.0:
            cls = MOS_CHARGE_CLASSES[(level, m.type)]
            if self.mos_charge == 'meyer':
                cls = MOS_MEYER_CLASSES.get((level, m.type))
                if cls is None:
                    raise SpiceImportError(f"model {m.name}: mos_charge='meyer' has no "
                                           f'level {level} yet (levels 2 and 3)')
        geometry = {k: values.pop(k) for k in ('l', 'w') if k in values}
        if level == 1:
            uo = values.pop('uo', values.pop('u0', 600.0))
            if 'kp' not in values and 'tox' in values:
                values['kp'] = uo * 1e-4 * EPS_OX / values['tox']
        ## (SPICE derives VTO from NSUB -- with TPG and NSS -- only where VTO
        ## is not given: level 2 does it (`MosLevel2Hdl`); levels 1 and 3 take
        ## VTO as given, default 0)
        if level != 2:
            if 'nsub' in values and 'vto' not in values and 'vt0' not in values:
                raise SpiceImportError(f'model {m.name}: VTO from NSUB is not supported '
                                       '(give VTO)')
            for k in ('tpg', 'nss'):
                values.pop(k, None)
        kw = self.translate(values, {1: MOS1_PARAMS, 2: MOS2_PARAMS}.get(level, MOS3_PARAMS),
                            m.name, cls.__name__)
        if 'vto' in kw and m.type == 'pmos':
            kw['vto'] = -kw['vto']
        if 'phi' not in kw and 'nsub' not in kw:
            kw['phi'] = 0.6
        inst = self.instance(f, w[5:], MOS_INSTANCE)
        if 'area' in inst:
            raise SpiceImportError('a MOSFET takes no area')
        for k in ('l', 'w'):
            if k not in inst and k in geometry:
                inst[k] = geometry[k]
        if level == 1 and 'as' in inst:
            inst['asrc'] = inst.pop('as')
        kw.update(inst)
        if self.mos_qpart is not None and cls in MOS_CHARGE_CLASSES.values():
            kw['qpart'] = float(self.mos_qpart)
        self.add(f, 'm', [f.node(x) for x in w[:4]], cls, kw, model=m)

