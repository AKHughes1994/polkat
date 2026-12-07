#!/usr/bin/env python3
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk
"""
Flag antennas whose calibrated amplitudes on one field are outliers from the
rest of the array, scan by scan. Run by 1GC_05 on each target.

For each scan and parallel hand (XX, YY):
1. Every unflagged visibility on CAL_1GC_ANTSCREEN_NCHAN channels is divided by
   the median amplitude at a similar baseline length (wavelengths), so source
   structure cancels.
2. An antenna's value is the median log ratio over all its visibilities.
3. Antennas more than CAL_1GC_ANTSCREEN_TARGET_NSIGMA robust sigma from the
   array, in either hand, are flagged for that scan: at most
   CAL_1GC_ANTSCREEN_MAX_FRAC of the antennas, worst first. The leading refant
   is reported, never flagged.

The field is read once, scan by scan in contiguous row blocks.

Usage: antenna_screen.py <ms> <field> <refant>
Writes antenna_flags_<field>.txt (flagdata list) and antenna_screen_<field>.json.
"""

import json
import os
import sys
import warnings

warnings.filterwarnings('ignore')

import dask
import numpy as np
from daskms import xds_from_ms, xds_from_table

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from oxkat import config as cfg

DATA_COLUMN = 'CORRECTED_DATA'
ROW_BLOCK = 50000                     # rows read at once
MIN_SAMPLES = 1000                    # fewest unflagged visibilities to judge an antenna in a scan
MAX_ITER = 5                          # reference rebuilds without the outliers, per scan
CORR_NAMES = {9: 'XX', 12: 'YY'}      # MS CORR_TYPE codes of the parallel hands
C = 299792458.0


def table_col(table, col):
    return xds_from_table(table, columns=[col])[0][col].values


def field_id(ms, field):
    names = [str(n) for n in table_col(f'{ms}::FIELD', 'NAME')]
    if field in names:
        return names.index(field)
    if field.isdigit():
        return int(field)
    sys.exit(f'antenna_screen: field {field} not in {ms}')


def robust_z(x):
    """(x - median) / (1.4826 MAD), ignoring NaN."""
    med = np.nanmedian(x)
    sigma = max(1.4826 * np.nanmedian(np.abs(x - med)), 1e-6)
    return (x - med) / sigma


def read_scan(ds, chans, corr_idx):
    """Amplitude (row, chan, hand), baseline length in wavelengths (row, chan), ANTENNA1, ANTENNA2."""
    freq = ds.attrs['freq'][chans]
    amp, uvl, a1, a2 = [], [], [], []
    for r0 in range(0, ds.sizes['row'], ROW_BLOCK):
        sub = ds.isel(row=slice(r0, r0 + ROW_BLOCK))
        data, flag, uvw, b1, b2 = dask.compute(sub[DATA_COLUMN].data[:, chans][:, :, corr_idx],
                                               sub.FLAG.data[:, chans][:, :, corr_idx],
                                               sub.UVW.data, sub.ANTENNA1.data, sub.ANTENNA2.data)
        cross = b1 != b2
        a = np.abs(data[cross]).astype(np.float32)
        a[flag[cross]] = np.nan
        a[a == 0] = np.nan
        amp.append(a)
        uvl.append((np.hypot(uvw[cross, 0], uvw[cross, 1])[:, None] * freq / C).astype(np.float32))
        a1.append(b1[cross])
        a2.append(b2[cross])
    return np.concatenate(amp), np.concatenate(uvl), np.concatenate(a1), np.concatenate(a2)


def antenna_values(amp, uvl, a1, a2, n_ant, exclude=()):
    """
    Per antenna and hand: median log amplitude ratio to its baseline-length bin,
    and sample count. Baselines to `exclude` antennas are left out of the bin
    medians, so an outlier does not shift the reference for everyone else.
    """
    values = np.full((n_ant, amp.shape[2]), np.nan)
    counts = np.zeros((n_ant, amp.shape[2]), dtype=int)
    ref_rows = ~np.isin(a1, list(exclude)) & ~np.isin(a2, list(exclude))
    for h in range(amp.shape[2]):
        a = amp[:, :, h]
        ok = np.isfinite(a)
        ref = ok & ref_rows[:, None]
        if ref.sum() < MIN_SAMPLES:
            continue
        edges = np.quantile(uvl[ref], np.linspace(0, 1, cfg.CAL_1GC_ANTSCREEN_UVBINS + 1))
        bins = np.clip(np.searchsorted(edges[1:-1], uvl), 0, cfg.CAL_1GC_ANTSCREEN_UVBINS - 1)
        ratio = np.full(a.shape, np.nan)
        for b in range(cfg.CAL_1GC_ANTSCREEN_UVBINS):
            in_bin = bins == b
            if (ref & in_bin).any():
                sel = ok & in_bin
                ratio[sel] = np.log(a[sel] / np.median(a[ref & in_bin]))
        for k in np.union1d(a1, a2):
            r = ratio[(a1 == k) | (a2 == k)]
            r = r[np.isfinite(r)]
            counts[k, h] = r.size
            if r.size >= MIN_SAMPLES:
                values[k, h] = np.median(r)
    return values, counts


def main():
    ms, field, refant = sys.argv[1].rstrip('/'), sys.argv[2], sys.argv[3]
    fid = field_id(ms, field)
    names = [str(n) for n in table_col(f'{ms}::ANTENNA', 'NAME')]
    ref = refant.split(',')[0].strip()
    ref = names[int(ref)] if ref.isdigit() else ref
    freq = table_col(f'{ms}::SPECTRAL_WINDOW', 'CHAN_FREQ')[0]
    corr_types = list(table_col(f'{ms}::POLARIZATION', 'CORR_TYPE')[0])
    corr_idx = [corr_types.index(c) for c in CORR_NAMES]
    hands = list(CORR_NAMES.values())
    chans = np.unique(np.linspace(0, len(freq) - 1, min(cfg.CAL_1GC_ANTSCREEN_NCHAN, len(freq))).astype(int))

    scans = xds_from_ms(ms, columns=[DATA_COLUMN, 'FLAG', 'UVW', 'ANTENNA1', 'ANTENNA2'],
                        taql_where=f'FIELD_ID=={fid}', group_cols=['DATA_DESC_ID', 'SCAN_NUMBER'])
    print(f'antenna_screen: {field} in {ms}, {len(scans)} scan(s), {len(chans)} channels, '
          f'hands {",".join(hands)}, threshold {cfg.CAL_1GC_ANTSCREEN_TARGET_NSIGMA} sigma, refant {ref}')

    flag_path = f'antenna_flags_{field}.txt'
    summary = {'field': field, 'refant': ref, 'scans': {}, 'notes': []}
    with open(flag_path, 'w') as out:
        for ds in scans:
            scan = int(ds.attrs['SCAN_NUMBER'])
            ds.attrs['freq'] = freq
            amp, uvl, a1, a2 = read_scan(ds, chans, corr_idx)

            # Repeat with the outliers' baselines out of the reference until the outliers settle
            outliers = []
            for _ in range(MAX_ITER):
                values, counts = antenna_values(amp, uvl, a1, a2, len(names), exclude=outliers)
                z = np.column_stack([robust_z(values[:, h]) for h in range(len(hands))])
                worst = np.nanmax(np.abs(z), axis=1)
                judged = np.isfinite(worst)
                found = [k for k in np.argsort(-np.nan_to_num(worst))
                         if judged[k] and worst[k] > cfg.CAL_1GC_ANTSCREEN_TARGET_NSIGMA]
                if set(found) == set(outliers):
                    break
                outliers = found

            if ref in names and names.index(ref) in outliers:
                k = names.index(ref)
                outliers.remove(k)
                summary['notes'].append(f'WARNING scan {scan}: leading refant {ref} is a {worst[k]:.1f} sigma '
                                        f'outlier; not flagged')
            cap = max(1, int(round(cfg.CAL_1GC_ANTSCREEN_MAX_FRAC * judged.sum())))
            flagged, skipped = outliers[:cap], outliers[cap:]
            if skipped:
                summary['notes'].append(f'WARNING scan {scan}: {len(outliers)} outliers, only the worst {cap} '
                                        f'flagged; also outlying: {", ".join(names[k] for k in skipped)}')

            for k in flagged:
                out.write(f"mode='manual' field='{field}' scan='{scan}' antenna='{names[k]}' "
                          f"reason='ANTSCREEN_SCAN{scan}'\n")
            detail = {names[k]: {h: round(float(z[k, j]), 1) for j, h in enumerate(hands)} for k in flagged}
            summary['scans'][scan] = {'antennas_judged': int(judged.sum()), 'flagged': detail}
            if flagged:
                summary['notes'].append(f'scan {scan}: flagged ' + ', '.join(
                    f'{a} (z {"/".join(f"{v:+.1f}" for v in d.values())})' for a, d in detail.items()))
            print(f'  scan {scan}: {judged.sum()} antennas judged, '
                  f'{", ".join(names[k] for k in flagged) if flagged else "none"} flagged')

    with open(f'antenna_screen_{field}.json', 'w') as j:
        json.dump(summary, j, indent=2)
    for note in summary['notes']:
        print(f'  {note}')
    print(f'antenna_screen: flag list {flag_path}')


if __name__ == '__main__':
    main()
