"""Target ions and screening chromatograms for external standard review."""

from collections import defaultdict
import math
from pathlib import Path

import numpy as np
from pyteomics import mass, mzml
from pyteomics.auxiliary import PyteomicsError


_PROTON_MASS = mass.nist_mass['H+'][0][0]
_ELECTRON_MASS = mass.nist_mass['e*'][0][0]
_ADDUCT_SHIFTS = {
    'positive': {
        '[M+H]+': _PROTON_MASS,
        '[M+Na]+': mass.calculate_mass(formula='Na') - _ELECTRON_MASS,
        '[M+K]+': mass.calculate_mass(formula='K') - _ELECTRON_MASS,
        '[M+NH4]+': mass.calculate_mass(formula='NH3') + _PROTON_MASS,
    },
    'negative': {
        '[M-H]-': -_PROTON_MASS,
        '[M+Cl]-': mass.calculate_mass(formula='Cl') + _ELECTRON_MASS,
        '[M+HCOO]-': mass.calculate_mass(formula='CH2O2') - _PROTON_MASS,
    },
}


def target_ions(formula, polarity, adducts=None):
    """Return theoretical monoisotopic m/z (Th) in the selected adduct order.

    The formula describes a neutral molecule. Pyteomics elemental masses are neutral atomic masses in Da. Its H+ carrier is a proton. Sodium and potassium lose an electron, chloride gains one, ammonia gains a proton and formic acid loses one. All supported ions have unit absolute charge.
    """
    if polarity not in _ADDUCT_SHIFTS:
        raise ValueError(f'Unknown scan polarity {polarity!r}')
    shifts = _ADDUCT_SHIFTS[polarity]
    try:
        neutral_mass = mass.calculate_mass(formula=formula)
    except PyteomicsError as error:
        raise ValueError(f'Invalid molecular formula {formula!r} ({error})') from error

    targets = []
    seen = set()
    for adduct in shifts if adducts is None else adducts:
        if adduct not in shifts:
            raise ValueError(f'Unsupported adduct {adduct!r} for {polarity} polarity')
        if adduct in seen:
            raise ValueError(f'Duplicate adduct {adduct!r}')
        seen.add(adduct)
        targets.append(dict(adduct=adduct, target_mz=neutral_mass + shifts[adduct]))
    if not targets:
        raise ValueError('Select at least one adduct')
    return targets


def _minutes(spectrum, path):
    scans = spectrum.get('scanList', {}).get('scan', [])
    scan = scans[0] if len(scans) == 1 else {}
    time_key = next((key for key in scan if getattr(key, 'accession', None) == 'MS:1000016'), None)
    time = scan.get(time_key)
    unit = getattr(time, 'unit_info', None)
    accession = getattr(time_key, 'unit_accession', None)
    if unit in ('second', 'UO:0000010') and accession in (None, 'UO:0000010'):
        divisor = 60
    elif unit in ('minute', 'UO:0000031') and accession in (None, 'UO:0000031'):
        divisor = 1
    else:
        raise ValueError(f'{path.name} spectrum {spectrum["id"]} needs a scan start time in seconds or minutes (found {unit!r}, {accession!r})')
    if not isinstance(time, (int, float)) or not math.isfinite(time) or time < 0:
        raise ValueError(f'{path.name} spectrum {spectrum["id"]} has invalid scan start time {time!r}')
    return time / divisor


def _read_injection(path, polarity, windows):
    seen = False
    with mzml.MzML(str(path), use_index=False, read_schema=False, decode_binary=False) as spectra:
        # Drop explicit tandem spectra before parsing their precursor or array metadata.
        # A referenceable parameter group can supply the level on the remaining spectra.
        for spectrum in spectra.iterfind("spectrum[not(*[@accession='MS:1000511' and number(@value) != 1])]"):
            if spectrum.get('ms level') != 1 or f'{polarity} scan' not in spectrum:
                continue
            if 'positive scan' in spectrum and 'negative scan' in spectrum:
                raise ValueError(f'{path.name} spectrum {spectrum["id"]} has ambiguous polarity')
            seen = True
            minutes = _minutes(spectrum, path)
            active = [(bounds, trace) for start, stop, bounds, trace in windows if start <= minutes <= stop]
            if not active:
                continue

            count = spectrum['defaultArrayLength']
            if count:
                if 'm/z array' not in spectrum or 'intensity array' not in spectrum:
                    raise ValueError(f'{path.name} spectrum {spectrum["id"]} is missing peak data')
                masses = spectrum['m/z array'].decode()
                intensities = spectrum['intensity array'].decode()
                if len(masses) != count or len(intensities) != count:
                    raise ValueError(f'{path.name} spectrum {spectrum["id"]} has inconsistent peak array lengths')

            totals = {}
            for bounds, trace in active:
                if bounds not in totals:
                    if count:
                        lower, upper = bounds
                        selected = (masses >= lower) & (masses <= upper)
                        total = float(np.sum(intensities, where=selected, dtype=np.float64))
                    else:
                        total = 0.0
                    if not math.isfinite(total):
                        raise ValueError(f'{path.name} spectrum {spectrum["id"]} has nonfinite ion intensity')
                    totals[bounds] = total
                trace['time'].append(minutes)
                trace['intensity'].append(totals[bounds])
    if not seen:
        raise ValueError(f'{path.name} contains no {polarity} MS1 scans')


def extract_traces(compounds, levels, mzml_dir, polarity, ppm, rt_window):
    """Attach one summed-ion chromatogram per candidate and injection in its mix.

    The mass half-window is in ppm about the theoretical ion. Retention times
    and their half-window are in minutes. An empty time array denotes no scans
    inside the window. A measured scan without a matching ion contributes zero.
    """
    if polarity not in _ADDUCT_SHIFTS:
        raise ValueError(f'Unknown scan polarity {polarity!r}')
    by_mix = defaultdict(lambda: defaultdict(list))
    for compound in compounds:
        for candidate in compound['candidates']:
            target = candidate['target_mz'] if 'target_mz' in candidate else compound['target_mz']
            tolerance = target * ppm / 1e6
            bounds = (np.float64(target - tolerance), np.float64(target + tolerance))
            candidate['traces'] = []
            by_mix[compound['mix']][bounds, candidate['rt']].append(candidate)

    for level in levels:
        filename = level['filename']
        windows = []
        groups = by_mix[level['mix']]
        for bounds, center in groups:
            trace = dict(filename=filename, level=level['level'], time=[], intensity=[])
            windows.append((center - rt_window, center + rt_window, bounds, trace))
            for candidate in groups[bounds, center]:
                candidate['traces'].append(trace)
        _read_injection(Path(mzml_dir) / filename, polarity, windows)
