#!/usr/bin/env python3
"""Summarize an xctrace Metal System Trace: GPU busy time vs gaps, intervals per label, and GPU counters.
   perf/profile_summary.py <trace>"""
import subprocess, sys, collections
import xml.etree.ElementTree as ET

def table(trace, schema):
    x = subprocess.run(['xcrun', 'xctrace', 'export', '--input', trace, '--xpath',
                        f'/trace-toc/run[@number="1"]/data/table[@schema="{schema}"]'], capture_output=True, text=True).stdout
    root = ET.fromstring(x)
    cols = [c.findtext('mnemonic') for c in root.iter('col')]
    ids = {}
    def val(e):
        if 'ref' in e.attrib: return ids[e.attrib['ref']]
        v = (e.text, e.attrib.get('fmt'))
        if 'id' in e.attrib: ids[e.attrib['id']] = v
        for c in e: val(c)   # register nested ids
        return v
    rows = []
    for r in root.iter('row'):
        rows.append(dict(zip(cols, [val(e) for e in r])))
    return rows

trace = sys.argv[1]
iv = table(trace, 'metal-gpu-intervals')
by = collections.defaultdict(lambda: [0, 0])
spans = []
for r in iv:
    try: s, d = int(r['start'][0]), int(r['duration'][0])
    except (TypeError, ValueError, KeyError): continue
    ch = (r.get('channel-name') or (None, ''))[1]; depth = (r.get('event-depth') or (None, ''))[1]
    lab = (r.get('event-label') or (None, ''))[1]
    by[(ch, depth)][0] += 1; by[(ch, depth)][1] += d
    if depth in ('0', None, '') or depth == '0': spans.append((s, s+d))
print(f'{len(iv)} GPU intervals')
for k, (n, d) in sorted(by.items(), key=lambda kv: -kv[1][1])[:12]:
    print(f'  {k[0]:<24} depth {k[1]:<3} n {n:7d}  total {d/1e6:9.1f} ms  mean {d/n/1e3:8.1f} us')
spans.sort()
if spans:
    t0, t1 = spans[0][0], max(e for _, e in spans)
    busy, cur_s, cur_e, gaps = 0, *spans[0], []
    for s, e in spans[1:]:
        if s > cur_e: busy += cur_e-cur_s; gaps.append(s-cur_e); cur_s, cur_e = s, e
        else: cur_e = max(cur_e, e)
    busy += cur_e-cur_s
    gaps.sort()
    print(f'top-level span {(t1-t0)/1e6:.1f} ms, busy {100*busy/(t1-t0):.1f} %, {len(gaps)} gaps, median {gaps[len(gaps)//2]/1e3 if gaps else 0:.1f} us, '
          f'p90 {gaps[int(.9*len(gaps))]/1e3 if gaps else 0:.1f} us, sum {sum(gaps)/1e6:.1f} ms')
