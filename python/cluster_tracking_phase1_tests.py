#!/usr/bin/env python3
"""Phase 1 cluster tracking checks. Run with python -u <this file>.
Use --verbose for per-event native diagnostic output.
"""
import argparse
import contextlib
import io
import math
import re
import traceback
import sys
import multitf

SEED = 42

class Inconclusive(Exception):
    pass

def make_chain(widths=(2,), heads=None, seed=SEED, length=12):
    proteins = [multitf.CoopTF(bind_ns_rate=0.5, unbind_ns_rate=1.0,
                unbind_s_rate=0.1, slide_rate=2.0, theta_b=0.5,
                theta_s=0.5, w=5.0, width=w) for w in widths]
    topology = multitf.SingleStrandTopo(proteins)
    sequence = [2.0 if i in (3, 6) else 0.01 for i in range(length)]
    initial = None
    if heads is not None:
        initial = [multitf.encode_state(multitf.StateType.FREE, 0, 0, 1, len(widths))] * length
        for pos, protein in heads:
            initial[pos] = multitf.encode_state(multitf.StateType.BOUND_NS, protein, 1, 1, len(widths))
    chain = multitf.MultiTFMarkovChain(length, topology, sequence, initial_state=initial)
    chain.set_seed(seed)
    return chain

def fixture(seed=SEED):
    # Widths 1, 2, 3 occupy sites 0, 1-2, 3-5; second cluster at 8-9.
    return make_chain((1, 2, 3), [(0, 1), (1, 2), (3, 3), (8, 2)], seed)

def diagnostic(chain, time=0.0, limit=10000, sizes=None, verbose=False):
    return chain.cluster_washout_test(on_binding_time=time, max_events=limit,
                                      cluster_sizes=sizes, verbose=verbose)

def close(a, b):
    return math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10)

def validate(r, all_selected=True):
    assert r['validation_passed'] and r['failed_checks'] == 0, r
    assert r['initial_cluster_count'] == len(r['initial_physical_clusters'])
    assert sum(g['size'] for g in r['initial_physical_clusters']) == r['initial_bound_proteins']
    assert r['selected_cluster_count'] == len(r['clusters'])
    ms = {m['molecule_id']: m for m in r['molecules']}
    assert len(ms) == len(r['molecules']), 'Duplicate molecule IDs'
    ids = []
    for c in r['clusters']:
        members = [ms[i] for i in c['molecule_ids']]
        ids.extend(c['molecule_ids'])
        assert len(members) == c['initial_size']
        assert all(m['initial_cluster_id'] == c['initial_cluster_id'] for m in members)
        times = [m['dissociation_time'] for m in members]
        assert times == list(c['dissociation_times'])
        observed = [t for t in times if t is not None]
        assert all(0 <= t <= r['observation_duration'] + 1e-10 for t in observed)
        assert c['remaining_proteins'] == times.count(None)
        for m in members:
            assert m['censored'] == (m['dissociation_time'] is None)
            assert (m['current_head'] is None) == (m['dissociation_time'] is not None)
        if observed:
            assert close(c['first_dissociation_time'], min(observed))
        else:
            assert c['first_dissociation_time'] is None
        if c['remaining_proteins'] == 0:
            assert c['completed'] and not c['censored']
            assert close(c['washout_time'], max(observed))
        else:
            assert not c['completed'] and c['censored'] and c['washout_time'] is None
    assert len(ids) == len(set(ids)) and set(ids) == set(ms)
    assert r['completed_cluster_count'] == sum(c['completed'] for c in r['clusters'])
    assert r['censored_cluster_count'] == sum(c['censored'] for c in r['clusters'])
    if all_selected:
        assert sum(c['initial_size'] for c in r['clusters']) == r['initial_bound_proteins']
        assert sum(c['remaining_proteins'] for c in r['clusters']) == r['remaining_bound_proteins']
    print(f"  events={r['event_count']}, checks={r['validation_checks']}, "
          f"initial={r['initial_bound_proteins']}, remaining={r['remaining_bound_proteins']}, "
          f"termination={r['termination_reason']}")
    return r

def fingerprint(r):
    return {k: r[k] for k in ('event_count', 'observation_duration', 'termination_reason',
             'initial_physical_clusters', 'clusters', 'molecules', 'remaining_bound_proteins')}

def test_mixed_widths(verbose):
    r = validate(diagnostic(fixture(), verbose=verbose))
    groups = r['initial_physical_clusters']
    assert sorted(g['size'] for g in groups) == [1, 3], groups
    g = next(g for g in groups if g['size'] == 3)
    members = sorted(g['molecules'], key=lambda m: m['head'])
    assert [(m['head'], m['width']) for m in members] == [(0, 1), (1, 2), (3, 3)]
    assert (g['left'], g['right']) == (0, 5)
    assert r['remaining_bound_proteins'] == 0
    print('  verified mixed-width cluster: heads [0, 1, 3], widths [1, 2, 3]')

def test_censoring(verbose):
    r = validate(diagnostic(fixture(), limit=2, verbose=verbose))
    assert r['event_count'] == 2
    assert r['remaining_bound_proteins'] >= 2
    assert r['censored_cluster_count'] > 0
    print('  incomplete clusters:', [(c['initial_cluster_id'], c['remaining_proteins'])
                                      for c in r['clusters'] if c['censored']])

def test_reproducibility(verbose):
    a = validate(diagnostic(fixture(), verbose=verbose))
    b = validate(diagnostic(fixture()))
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        c = diagnostic(fixture(), verbose=True)
    validate(c)
    assert fingerprint(a) == fingerprint(b) == fingerprint(c)
    print('  identical results with identical seeds, including verbose mode')

def test_neutrality(verbose):
    # Diagnostic output exposes washout events; ordinary full recording exposes native arrays.
    tracked, baseline = fixture(), fixture()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = diagnostic(tracked, verbose=True)
    log = buf.getvalue()
    if verbose:
        print(log)
    validate(r)
    traces = []
    for block in re.split(r'=== EVENT \d+ ===', log)[1:]:
        time = re.search(r'Washout time:\s*([\d.eE+\-]+)', block)
        edit = re.search(r'Edit:\s*(\w+)\(side=(\d+), protein=(\d+)\)', block)
        pos = re.search(r'^Position:\s*(\d+)', block, re.M)
        if not (time and edit and pos):
            raise Inconclusive('Diagnostic output format differs; cannot parse event trace')
        traces.append((float(time[1]), edit[1], int(pos[1]), int(edit[3]), int(edit[2])))
    assert len(traces) == r['event_count'] and traces
    baseline.run_off_binding_test(on_binding_time=0.0, iterations=1,
                                 recording_mode=multitf.RecordingMode.FULL_TRAJECTORY)
    events = baseline.get_events()
    markers = baseline.get_occupancy_markers()
    print('  baseline markers:', list(zip(markers['phase'], markers['time'], markers['occupancy'])))
    shutdown = [i for i, phase in enumerate(markers['phase']) if phase == 'binding_off']
    if len(shutdown) != 1:
        raise Inconclusive('Cannot identify unique baseline binding_off marker')
    i = shutdown[0]
    start = int(markers['event_count'][i]); t0 = float(markers['time'][i])
    if int(markers['occupancy'][i]) != r['initial_bound_proteins']:
        raise Inconclusive('Ordinary washout starts from a different configuration; comparison is not controlled')
    analysis = multitf.TrajectoryAnalysis(baseline)
    expected = fixture().get_current_state().tolist()
    if analysis.get_state_at(t0).tolist() != expected:
        raise Inconclusive('Ordinary washout shutdown state differs from diagnostic fixture')
    native = [(float(t)-t0, multitf.edit_type_name(int(e)), int(p), int(prot), int(side))
              for t,e,p,prot,side in zip(events['time'][start:], events['edit'][start:],
                   events['index'][start:], events['protein'][start:], events['side'][start:])]
    assert len(native) == len(traces), f'Event counts differ: diagnostic={len(traces)}, baseline={len(native)}'
    for j, (a,b) in enumerate(zip(traces,native), 1):
        # Diagnostic stream uses six significant digits in the supplied example.
        assert math.isclose(a[0], b[0], rel_tol=5.1e-6, abs_tol=1e-10), (j,a,b)
        assert a[1:] == b[1:], (j,a,b)
    assert tracked.get_current_state().tolist() == baseline.get_current_state().tolist()
    print(f'  matched {len(native)} washout events and final state; times compared at print precision')

def test_reset(verbose):
    chain = fixture()
    a = validate(diagnostic(chain, verbose=verbose))
    assert a['remaining_bound_proteins'] == 0
    import copy
    saved = copy.deepcopy(a)
    chain.reset_trajectory()  # documented: retains the current (empty) configuration
    chain.set_seed(43)
    b = validate(diagnostic(chain, time=8.0, verbose=verbose))
    fresh = make_chain((1, 2, 3), seed=43)
    c = validate(diagnostic(fresh, time=8.0))
    assert a == saved, 'Previous Python result mutated'
    assert c['initial_bound_proteins'] > 0, 'Fresh reference is empty; choose another seed'
    assert fingerprint(b) == fingerprint(c), 'Reused and fresh chain results differ'
    print('  previous results unchanged; reused chain matches fresh chain')

def test_filter(verbose):
    a = validate(diagnostic(fixture(), verbose=verbose))
    b = validate(diagnostic(fixture(), sizes=[3]), all_selected=False)
    assert b['initial_cluster_size_distribution'] == a['initial_cluster_size_distribution']
    assert [c['initial_size'] for c in b['clusters']] == [3]
    assert b['event_count'] == a['event_count']
    assert close(b['clusters'][0]['washout_time'], next(c['washout_time'] for c in a['clusters'] if c['initial_size']==3))
    print('  selected only initial size 3; physical washout unchanged')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args()
    tests = [('Mixed protein widths', test_mixed_widths), ('Right censoring', test_censoring),
             ('Diagnostic reproducibility', test_reproducibility), ('Tracking neutrality', test_neutrality),
             ('Tracker reset', test_reset), ('Cluster size filtering', test_filter)]
    print('multitf:', multitf.__file__)
    results = []
    for name, test in tests:
        print('\n' + '='*72 + '\n' + name + '\n' + '='*72, flush=True)
        try:
            test(args.verbose)
        except Inconclusive as exc:
            status = 'INCONCLUSIVE'; print(exc)
        except Exception:
            status = 'FAIL'; traceback.print_exc(file=sys.stdout)
        else:
            status = 'PASS'
        results.append((name, status)); print(f'{status}: {name}', flush=True)
    print('\n' + '='*72 + '\nFINAL SUMMARY\n' + '='*72)
    for name, status in results:
        print(f'{status:14} {name}')
    return 1 if any(s == 'FAIL' for _,s in results) else 2 if any(s == 'INCONCLUSIVE' for _,s in results) else 0

if __name__ == '__main__':
    sys.exit(main())
