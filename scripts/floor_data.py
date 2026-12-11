"""Campaign 11 data access: IEA EBC Annex 71 Twin House O5, main experiment (CC BY-SA 4.0 data, read from
results/11/private/ only; nothing from it is copied into tracked files).

Reads the released .xlsx files with the standard library only (zipfile + ElementTree). Two kinds of columns:

* INPUT columns (supply temperature, flow, room and cellar air, setpoints, internal gains, weather): read freely by
  load_inputs().
* OUTCOME columns (return temperatures, calculated circuit power, heat-flux sensors): load_outcomes() refuses to read
  them unless results/11/protocol.sha256 exists and its first hash equals the sha256 of results/11-protocol.md.
  This is the rule "outcome values stay unseen until the protocol is hashed".

Excel date serial -> minutes since 2018-12-07 00:00 (serial 43441.0).
"""
from __future__ import annotations

import hashlib
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRIV = os.path.join(ROOT, "results", "11", "private")
MAIN = os.path.join(PRIV, "x", "03_main", "03_Data_Main_Experiment")
F_BLIND = os.path.join(MAIN, "Experiment1 - blind", "Twin_house_O5_exp1_10min.xlsx")
F_FULL1 = os.path.join(MAIN, "Experiment1 - open", "Twin_house_O5_exp1_full1_10min.xlsx")
F_FULL2 = os.path.join(MAIN, "Experiment1 - open", "Twin_house_O5_exp1_full2_10min.xlsx")
F_WEATHER = os.path.join(MAIN, "Weather Data", "Twin_house_weather_exp1_10min_compensated.xlsx")
DERIVED = os.path.join(PRIV, "derived")
SERIAL0 = 43441.0  # 2018-12-07 00:00
OUTCOME_RE = re.compile(r"(Tret|_HF$|calc_thP|_HF_|_STe|_STi|Trad|_110_OT)")
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def _read_sheet(path: str, want):
    """Return {header: np.array float, NA -> nan} for headers where want(header) is true. First sheet only."""
    z = zipfile.ZipFile(path)
    ss = [''.join(t.text or '' for t in si.iter('{%s}t' % NS['m']))
          for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', NS)]
    hdr: dict[str, str] = {}
    cols: dict[str, list] = {}
    n = 0
    for _, el in ET.iterparse(z.open('xl/worksheets/sheet1.xml')):
        if el.tag.endswith('}row'):
            n += 1
            if n == 1:
                for c in el.findall('m:c', NS):
                    v = c.find('m:v', NS)
                    if v is not None and c.get('t') == 's':
                        name = ss[int(v.text)]
                        col = re.match('[A-Z]+', c.get('r')).group(0)
                        k = 1
                        base = name
                        while name in hdr.values():  # a repeated header (full2 has DATE twice): later ones are 'DATE#2', ...
                            k += 1
                            name = "%s#%d" % (base, k)
                        hdr[col] = name
                        if want(name):
                            cols[name] = []
                keep = {k: v for k, v in hdr.items() if v in cols}
            else:
                row = {}
                for c in el.findall('m:c', NS):
                    col = re.match('[A-Z]+', c.get('r')).group(0)
                    if col in keep:
                        v = c.find('m:v', NS)
                        if v is None or c.get('t') == 's':
                            row[keep[col]] = np.nan
                        else:
                            row[keep[col]] = float(v.text)
                for name in cols:
                    cols[name].append(row.get(name, np.nan))
            el.clear()
    return {k: np.array(v) for k, v in cols.items()}


OUT_WANT = re.compile(r"^(DATE|o5_UFH_(living|dining)[A-Za-z0-9]*_(Tret|calc_thP|HF)|o5_UFH_(dining_calc_thP|livingC[123]_calc_thP|livingC[123]_Tret))$")
INPUT_WANT = re.compile(r"^(DATE|o5_UFH_(GF_Tsup|dining_VFR|kitchen_VFR|bath_VFR|bed_VFR|livingC[123]_VFR|"
                        r"all_afterELheat_(Tsup|VFR))|o5_aroom_[a-z0-9]+_110_AT|o5_cellar_285_AT2?|"
                        r"o5_aroom_[a-z0-9]+_IHS_elP|Tset_[a-z0-9]+|o5_HeatPump_(Tsup|VFR|DeFrost)|o5_DHW_tapping_calc_thP)$")


def load_inputs(refresh: bool = False) -> dict:
    """Input channels, 10-min means; minutes since 2018-12-07 00:00 in 't_min'. Cached as an npz in private/derived."""
    os.makedirs(DERIVED, exist_ok=True)
    cache = os.path.join(DERIVED, "inputs_10min.npz")
    if os.path.exists(cache) and not refresh:
        return dict(np.load(cache))
    out = {}
    for path in (F_BLIND, F_FULL1):
        d = _read_sheet(path, lambda h: bool(INPUT_WANT.match(h)) and not OUTCOME_RE.search(h))
        for k, v in d.items():
            if k not in out or np.isnan(out[k]).sum() > np.isnan(v).sum():  # prefer the filled one (full1 for room air)
                out[k] = v
    out["t_min"] = np.round((out.pop("DATE") - SERIAL0) * 1440.0)
    np.savez(cache, **out)
    return out


def protocol_hash_ok() -> bool:
    hf = os.path.join(ROOT, "results", "11", "protocol.sha256")
    pf = os.path.join(ROOT, "results", "11-protocol.md")
    if not (os.path.exists(hf) and os.path.exists(pf)):
        return False
    rec = open(hf).read().split()[0]
    return rec == hashlib.sha256(open(pf, "rb").read()).hexdigest()


def load_outcomes(refresh: bool = False) -> dict:
    """Outcome channels of the living and dining circuits (return temperature, calculated power, heat flux)."""
    synth = os.environ.get("FLOOR_SYNTH_OUTCOMES")
    if synth:  # rehearsal only: a SYNTHETIC outcome file built by floor_synth.py; never set for the real runs
        print("WARNING: SYNTHETIC OUTCOMES from %s" % synth, file=sys.stderr)
        return dict(np.load(synth))
    if not protocol_hash_ok():
        raise PermissionError("outcome channels are read only after results/11/protocol.sha256 matches results/11-protocol.md")
    os.makedirs(DERIVED, exist_ok=True)
    cache = os.path.join(DERIVED, "outcomes_10min.npz")
    if os.path.exists(cache) and not refresh:
        return dict(np.load(cache))
    d = _read_sheet(F_FULL2, lambda h: bool(OUT_WANT.match(h)))
    d["t_min"] = np.round((d.pop("DATE") - SERIAL0) * 1440.0)
    np.savez(cache, **d)
    return d


if __name__ == "__main__":
    d = load_inputs(refresh="--refresh" in sys.argv)
    print(len(d["t_min"]), "rows;", len(d), "input arrays")
    print(sorted(k for k in d if k != "t_min"))


def load_room_profile() -> dict:
    """Input channels of the living room from the full2 file (which also holds outcome columns, never read here): air at
    10, 110, 170 cm and the globe temperature at 110 cm. Column-restricted: the whitelist below is the only thing read."""
    ok = {"DATE.1", "o5_aroom_living_010_AT", "o5_aroom_living_110_AT", "o5_aroom_living_110_GT", "o5_aroom_living_170_AT"}
    d = _read_sheet(F_FULL2, lambda h: h in ok)
    d["t_min"] = np.round((d.pop("DATE.1") - SERIAL0) * 1440.0)
    return d
