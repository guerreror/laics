#!/usr/bin/env python3
import sys
import os
import yaml
import demes
import subprocess
import argparse
import re
import json
import shutil
from collections import defaultdict, deque
from pathlib import Path

# ---------- File paths ----------
EXECUTABLE_ARG  = "./executables/labp_v21"
EXECUTABLE_SMC  = "./executables/labp_smc"

cli = argparse.ArgumentParser(description="Run laBP ARG or SMC from a YAML config.")
cli.add_argument(
    "--config",
    required=True,
    help="Parameter YAML to load from SMC_input or ARG_input.",
)
cli.add_argument(
    "--mode",
    required=True,
    choices=("smc", "arg"),
    help="Simulation mode; selects the executable and argument layout.",
)
cli.add_argument(
    "--demes",
    required=True,
    help="Demes YAML to load from SMC_input or ARG_input.",
)
cli.add_argument(
    "--output-dir",
    default=".",
    help="Directory for generated migration matrices.",
)
cli_args = cli.parse_args()
PARAMETERS_YAML = cli_args.config
DEMES_YAML = cli_args.demes
smc_flag = "1" if cli_args.mode == "smc" else "0"


# if users wish to parallel process replicates and merge results
def slurm_mode_enabled(value):
    if isinstance(value, bool):
        return value
    text = str(value or "0").strip().lower()
    if text in {"0", "false"}:
        return False
    if text in {"1", "true"}:
        return True
    raise ValueError("SlurmMode must be 0, 1, false, or true.")


# Slurm workers receive generated parameter files with SlurmMode removed, so
# only the user's original SMC invocation enters this submission path.
if smc_flag == "1":
    try:
        with open(PARAMETERS_YAML, "r") as parameter_handle:
            launch_parameters = yaml.safe_load(parameter_handle) or {}
        use_slurm = slurm_mode_enabled(launch_parameters.get("SlurmMode", False))
    except Exception as error:
        print(f"Error checking SlurmMode in {PARAMETERS_YAML}: {error}", file=sys.stderr)
        raise SystemExit(1)

    if use_slurm:
        root = Path(__file__).resolve().parents[1]
        submitter = root / "tools" / "submit_smc_slurm.py"
        command = [
            sys.executable,
            str(submitter),
            "--config",
            str(Path(PARAMETERS_YAML).resolve()),
            "--demes",
            str(Path(DEMES_YAML).resolve()),
        ]
        raise SystemExit(subprocess.run(command, cwd=root).returncode)

OUTPUT_DIR = Path(cli_args.output_dir).resolve()
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
MIGRATION_JSON = str(OUTPUT_DIR / "migration_matrices.json")
ADJUSTED_STANDARD_MIGRATION_JSON = str(OUTPUT_DIR / "adjusted_standard_migration_matrices.json")
ADJUSTED_INVERTED_MIGRATION_JSON = str(OUTPUT_DIR / "adjusted_inverted_migration_matrices.json")
ORIGINAL_MIGRATION_JSON = str(OUTPUT_DIR / "original_migration_matrices.json")
RUN_DETAILS = str(OUTPUT_DIR / "run_details.txt")

# ---------- Defaults ----------
parameters = {
    "seed":         "1",
    "nruns":        "1",
    "kingman_coal": "1",
    "drift_sim":    "0",
    "msOutput":     "0",
    "popSizeVec":   "1000 1000",
    "inv_freq":     "0.2 ",
    "speciation":   "0 0 0",
    "demography":   "0 0 0",
    "inv_age":      "0",
    "migRate":      "0.02",
    "BasesPerMorgan":"1e8",
    "randPhi":      "0",
    "phi":          "0.2",
    "invRange":     "0 1e3",
    "fixedSNPs":    "1 10 1e-6",
    "randSNPs":       "0",
    "snpPositions": "500 550 600 650 700 750 800 850 900 950",
    "randomSample": "0",
    "pop0":         "10 0",
    "gc":           "0.0",
    "homo_gc":      "0.0",
    "dr":           "0.0",
    "tractSize":    "200",
    "hopInformation": "0",
}

YAML_KEY_ALIASES = {
    "Seed": "seed",
    "NumberOfReplicates": "nruns",
    "KingmanCoal": "kingman_coal",
    "DriftSimulation": "drift_sim",
    "MSOutput": "msOutput",
    "InversionFrequency": "inv_freq",
    "InversionAge": "inv_age",
    "MigrationRate": "migRate",
    "RandPhi": "randPhi",
    "Phi": "phi",
    "InversionRange": "invRange",
    "FixedSNPs": "fixedSNPs",
    "RandomSNPs": "randSNPs",
    "SiteNodePositions": "snpPositions",
    "RandomSample": "randomSample",
    "HeterokaryotypicGeneConversionRate": "gc",
    "GeneConversionRate": "gc",
    "HomokaryotypicGeneConversionRate": "homo_gc",
    "DoubleRecombinationRate": "dr",
    "TractSize": "tractSize",
    "HopInformation": "hopInformation",
}

# ---------- Helpers for demes ----------
def epoch_start_size(epoch):
    return int(epoch.start_size)

def leaf_demes(graph):
    return [d for d in graph.demes if d.epochs and d.epochs[-1].end_time == 0]

def pop_index_order(leaves):
    def keyfn(name):
        m = re.fullmatch(r"pop(\d+)", name)
        if m: return (0, int(m.group(1)))
        return (1, name)
    names = sorted([d.name for d in leaves], key=keyfn)
    return {name: i for i, name in enumerate(names)}

def build_children_map(graph):
    children = defaultdict(list)
    for d in graph.demes:
        if getattr(d, "ancestors", None):
            if len(d.ancestors) > 1:
                raise NotImplementedError(
                    f"Admixture is not supported for this parser (deme={d.name}, ancestors={d.ancestors})."
                )
            parent = d.ancestors[0]
            children[parent].append(d.name)
    for p in children:
        children[p].sort(key=lambda x: (x.startswith("pop"), x))
    return children

def leaves_under(node, children, leafset):
    out = []
    q = deque([node])
    while q:
        u = q.popleft()
        if u in leafset:
            out.append(u)
        for v in children.get(u, []):
            q.append(v)
    return out

def find_roots(graph):
    return [d.name for d in graph.demes if len(getattr(d, "ancestors", [])) == 0]

def pick_root(graph):
    roots = find_roots(graph)
    if not roots:
        raise ValueError("No root deme (a deme with no ancestors) found in demes.yaml")
    if len(roots) == 1:
        return roots[0]
    by_name = {d.name: d for d in graph.demes}
    roots.sort(key=lambda n: by_name[n].start_time, reverse=True)
    return roots[0]

def fmt_time(x):
    try:
        if x == float("inf"):
            return "inf"
        return f"{x:g}"
    except Exception:
        return str(x)

def ancestor_size_at(deme, T):
    eps = 1e-9
    for ep in deme.epochs:
        if abs(ep.end_time - T) < eps:
            return int(ep.start_size)
    for ep in deme.epochs:
        if ep.end_time > T:
            return int(ep.start_size)
    return int(deme.epochs[-1].start_size)

def render_tree_ascii(graph, only_these_leaves=None):
    children = build_children_map(graph)
    root = pick_root(graph)
    by_name = {d.name: d for d in graph.demes}

    if only_these_leaves:
        needed = set()
        parents = {c: (by_name[c].ancestors[0] if getattr(by_name[c], "ancestors", None) else None)
                   for c in by_name}
        for leaf in only_these_leaves:
            u = leaf
            while u is not None and u not in needed:
                needed.add(u)
                u = parents[u]
        pruned = {p: [c for c in cs if c in needed] for p, cs in children.items() if p in needed}
        children = pruned

    lines = []
    def dfs(u, prefix="", depth=0, is_last=True):
        connector = "" if depth == 0 else ("└─ " if is_last else "├─ ")
        label = f"{u}  (start={fmt_time(by_name[u].start_time)})"
        lines.append(prefix + connector + label)
        kids = children.get(u, [])
        for i, v in enumerate(kids):
            last = (i == len(kids) - 1)
            next_prefix = prefix if depth == 0 else prefix + ("   " if is_last else "│  ")
            dfs(v, next_prefix, depth + 1, last)
    dfs(root)
    return "\n".join(lines)

def write_migration_matrices_from_demes(graph, leaf_order, spec_events,
                                        initial_freqs, inversion_age,
                                        out_json=MIGRATION_JSON,
                                        adjusted_standard_json=ADJUSTED_STANDARD_MIGRATION_JSON,
                                        adjusted_inverted_json=ADJUSTED_INVERTED_MIGRATION_JSON,
                                        original_json=ORIGINAL_MIGRATION_JSON):
    matrices, times = graph.migration_matrices()
    deme_order = [d.name for d in graph.demes]
    deme_index = {name: i for i, name in enumerate(deme_order)}


    # BAT: some cases will have migration rates less than 10e-6
    def adjust_diagonal(matrix, digits=10):

        adjusted = []
        for i, row in enumerate(matrix):
            out_row = [float(x) for x in row]
            off_diag_sum = sum(out_row[j] for j in range(len(out_row)) if j != i)
            out_row[i] = 1.0 - off_diag_sum
            adjusted.append([round(x, digits) for x in out_row])
        return adjusted

    original_payload = {
        "deme_order": deme_order,
        "matrices": {
            str(int(t)): adjust_diagonal(matrix)
            for t, matrix in sorted(zip(times, matrices), key=lambda x: x[0])
        },
    }
    with open(original_json, "w") as f:
        json.dump(original_payload, f, indent=4)

    with open(original_json, "r") as f:
        original_payload = json.load(f)

    pairs = [(float(t), matrix) for t, matrix in original_payload["matrices"].items()]
    pairs.sort(key=lambda x: x[0])
    spec_by_time = defaultdict(list)
    # need frequency (F) now that we're adjusting migration matrices for context sizes
    for A, B, T, F, _ in spec_events:
        spec_by_time[T].append((int(A), int(B), float(F)))
    spec_times = sorted(spec_by_time)
    next_spec_idx = 0

    children = build_children_map(graph)
    by_name = {d.name: d for d in graph.demes}
    leafset = set(leaf_order)
    active_groups = [[name] for name in leaf_order]
    active_names = list(leaf_order)
    #need to track frequencies for context-size adjustment
    active_freqs = [float(x) for x in initial_freqs]
    if len(active_freqs) != len(active_names):
        raise ValueError(
            f"Expected {len(active_names)} initial inversion frequencies, "
            f"got {len(active_freqs)}."
        )

    def parent_for_merge(A, B, T):
        merged = set(active_groups[A]) | set(active_groups[B])
        for parent, kids in children.items():
            if abs(min(by_name[ch].start_time for ch in kids) - T) > 1e-9:
                continue
            if set(leaves_under(parent, children, leafset)) == merged:
                return parent
        return active_names[A]

    def apply_speciation_until(t):
        nonlocal next_spec_idx
        while next_spec_idx < len(spec_times):
            T = spec_times[next_spec_idx]
            if T > t + 1e-9:
                break
            for A, B, parent_freq in spec_by_time[T]:
                if A < len(active_groups) and B < len(active_groups):
                    active_names[A] = parent_for_merge(A, B, T)
                    active_groups[A].extend(active_groups[B])
                    active_freqs[A] = parent_freq
                    del active_groups[B]
                    del active_names[B]
                    del active_freqs[B]
            next_spec_idx += 1

    def source_matrix_at(t):
        chosen = pairs[0][1]
        for mt, mat in pairs:
            if mt <= t + 1e-9:
                chosen = mat
            else:
                break
        return chosen

    payload = {}
    adjusted_standard_payload = {}
    adjusted_inverted_payload = {}
    # Context-size-adjusted migration rates must be recalculated whenever a
    # population-size epoch changes, as well as at migration/speciation epochs.
    demographic_times = [
        float(epoch.end_time)
        for deme in graph.demes
        for epoch in deme.epochs
        if 0 < epoch.end_time < float("inf")
    ]
    output_time_values = (
        list(times)
        + [ev[2] for ev in spec_events]
        + demographic_times
    )
    # If inv age is >0, include it so context frequencies are updated there too.
    if inversion_age > 0:
        output_time_values.append(float(inversion_age))
    output_times = sorted(set(output_time_values))
    for t in output_times:
        apply_speciation_until(t)
        src = source_matrix_at(t)
        remapped = []
        for rn in active_names:
            row = []
            for cn in active_names:
                if rn in deme_index and cn in deme_index:
                    row.append(float(src[deme_index[rn]][deme_index[cn]]))
                else:
                    row.append(0.0)
            remapped.append(row)
        payload[str(int(t))] = adjust_diagonal(remapped)

        # Precompute the full context-size conversion used for backward migration.
        # ARG/x0 retain the raw schedule and their existing q1/q2 calculation.
        active_sizes = [float(by_name[name].size_at(t)) for name in active_names]
        # If the inversion has reached its age, we set the effective frequencies to zero for the purpose of context-size adjustment.
        effective_freqs = (
            [0.0] * len(active_freqs)
            if inversion_age > 0 and t + 1e-9 >= inversion_age
            else active_freqs
        )

        def adjusted_for_arrangement(inverted):
            context_sizes = [
                size * (freq if inverted else 1.0 - freq)
                for size, freq in zip(active_sizes, effective_freqs)
            ]
            adjusted_matrix = []
            for i, row in enumerate(remapped):
                adjusted_row = []
                for j, raw_rate in enumerate(row):
                    if i == j or context_sizes[i] <= 0.0:
                        adjusted_row.append(0.0)
                    else:
                        adjusted_row.append(
                            float(raw_rate) * context_sizes[j] / context_sizes[i]
                        )
                adjusted_matrix.append(adjusted_row)
            return adjust_diagonal(adjusted_matrix, digits=12)

        adjusted_standard_payload[str(int(t))] = adjusted_for_arrangement(False)
        adjusted_inverted_payload[str(int(t))] = adjusted_for_arrangement(True)

    with open(out_json, "w") as f:
        json.dump(payload, f, indent=4)
    with open(adjusted_standard_json, "w") as f:
        json.dump(adjusted_standard_payload, f, indent=4)
    with open(adjusted_inverted_json, "w") as f:
        json.dump(adjusted_inverted_payload, f, indent=4)

# ---------- Speciation (sizes + events) ----------
def build_speciation_from_demes(graph, ancestor_freqs=None, default_F=0.2):
    leaves = leaf_demes(graph)
    if not leaves:
        raise ValueError("No present-day demes (end_time==0) found.")
    idx_map = pop_index_order(leaves)
    leaf_names_in_order = [name for name, _ in sorted(idx_map.items(), key=lambda kv: kv[1])]

    sizes = []
    for name in leaf_names_in_order:
        d = next(dd for dd in leaves if dd.name == name)
        sizes.append(str(epoch_start_size(d.epochs[-1])))

    children = build_children_map(graph)
    by_name = {d.name: d for d in graph.demes}
    leafset = set(leaf_names_in_order)
    active_groups = [[name] for name in leaf_names_in_order]

    def find_group_idx(leaf):
        for i, g in enumerate(active_groups):
            if leaf in g:
                return i
        raise RuntimeError(f"Leaf {leaf} not found in current groups")

    internal_nodes = list(children.keys())
    internal_nodes.sort(key=lambda n: min((by_name[c].start_time for c in children[n])), reverse=False)

    events = []

    def get_parent_F(parent):
        if ancestor_freqs is None:
            return float(default_F)
        if parent not in ancestor_freqs:
            raise ValueError(f"AncestorFrequencies is missing a value for internal node '{parent}'")
        F = float(ancestor_freqs[parent])
        if not (0.0 <= F <= 1.0):
            raise ValueError(f"AncestorFrequencies['{parent}'] must be in [0,1], got {F}")
        return F

    def leaves_under_name(name):
        return sorted(leaves_under(name, children, leafset))

    for parent in internal_nodes:
        child_sets = []
        for child in children[parent]:
            under = leaves_under_name(child)
            if under:
                child_sets.append((child, under))
        if len(child_sets) < 2:
            continue

        T = min(by_name[ch].start_time for ch, _ in child_sets)
        R = ancestor_size_at(by_name[parent], T)
        F_parent = get_parent_F(parent)

        child_sets.sort(key=lambda x: find_group_idx(x[1][0]))
        sink_under = child_sets[0][1]

        for _, under in child_sets[1:]:
            A = find_group_idx(sink_under[0])
            B = find_group_idx(under[0])
            events.append((A, B, T, F_parent, R))
            active_groups[A].extend(active_groups[B])
            del active_groups[B]

    pop_sizes_str = " ".join(sizes)
    if events:
        speciation_flat = ["1"]
        for (A, B, T, F, R) in events:
            speciation_flat += [str(A), str(B), f"{T:g}", f"{F:g}", str(R)]
        speciation_str = " ".join(speciation_flat)
    else:
        speciation_str = "0 0 0"

    debug_info = {
        "leaf_order": leaf_names_in_order,
        "events": events,
    }
    return pop_sizes_str, speciation_str, debug_info

# ---------- Demography (built from all demes) ----------
def build_demography_from_demes_full(graph, leaf_order, spec_events):
    npops   = len(leaf_order)

    children = build_children_map(graph)
    leafset  = set(leaf_order)

    def leaves_under_name(name):
        return sorted(leaves_under(name, children, leafset))

    demog_records = defaultdict(list)
    for d in graph.demes:
        for ep in d.epochs:
            if ep.end_time and ep.end_time > 0:
                demog_records[ep.end_time].append((d.name, int(ep.start_size)))

    if not demog_records:
        return "0 0 0"

    merges_at_time = defaultdict(list)
    for (A, B, T, _, _) in spec_events:
        merges_at_time[T].append((A, B))

    active_groups = [[name] for name in leaf_order]

    def group_index_for_deme(name):
        target = set(leaves_under_name(name))
        for i, g in enumerate(active_groups):
            if set(g) == target:
                return i
        return None

    demog_entries = ["1"]

    for t in sorted(demog_records.keys()):
        sizes = [0] * npops

        for name, sz in demog_records[t]:
            gi = group_index_for_deme(name)
            if gi is not None and gi < len(active_groups):
                sizes[gi] = sz

        if any(v != 0 for v in sizes[:len(active_groups)]):
            demog_entries.append(f"{t:g}")
            demog_entries += [str(v) for v in sizes]

        for (A, B) in sorted(merges_at_time.get(t, []), key=lambda x: (x[0], x[1])):
            if A < len(active_groups) and B < len(active_groups):
                active_groups[A].extend(active_groups[B])
                del active_groups[B]

    if len(demog_entries) == 1:
        return "0 0 0"

    return " ".join(demog_entries)


# ---------- Load parameter YAML ----------
try:
    with open(PARAMETERS_YAML, 'r') as f:
        other_params = yaml.safe_load(f) or {}
except Exception as e:
    print(f"Error loading {PARAMETERS_YAML}: {e}", file=sys.stderr)
    sys.exit(1)

TREE_OUTPUT_DIR = None
if smc_flag == "1":
    tree_output_root = other_params.get(
        "TreeOutputDirectory", other_params.get("tree_output_directory", "")
    )
    tree_output_root = os.path.expandvars(str(tree_output_root or "")).strip()
    if tree_output_root:
        TREE_OUTPUT_DIR = Path(tree_output_root).expanduser().resolve() / OUTPUT_DIR.name / "smc_trees"
    else:
        TREE_OUTPUT_DIR = OUTPUT_DIR / "smc_trees"
    if TREE_OUTPUT_DIR.is_symlink():
        TREE_OUTPUT_DIR.unlink()
    elif TREE_OUTPUT_DIR.exists():
        shutil.rmtree(TREE_OUTPUT_DIR)
    TREE_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Copy keys from parameter YAML
for key, val in (other_params or {}).items():
    key = YAML_KEY_ALIASES.get(str(key), str(key))
    # copy any known key from defaults
    if key in parameters:
        parameters[key] = str(val)
        continue
    # Copy user-facing per-pop sample strings: pop0, pop1, pop2, ...
    if re.fullmatch(r"pop\d+", key):
        parameters[key] = str(val)

EXECUTABLE = EXECUTABLE_SMC if smc_flag == "1" else EXECUTABLE_ARG

ancestor_freqs = other_params.get("AncestorFrequencies", other_params.get("ancestor_frequencies", None))
if ancestor_freqs is not None and not isinstance(ancestor_freqs, dict):
    print(f"Error: 'AncestorFrequencies' in {PARAMETERS_YAML} must be a mapping (dict).", file=sys.stderr)
    sys.exit(1)

deme_params = other_params.get("Demes", other_params.get("demes", None))
if deme_params is not None and not isinstance(deme_params, dict):
    print(f"Error: 'Demes' in {PARAMETERS_YAML} must be a mapping (dict).", file=sys.stderr)
    sys.exit(1)

samples_block = other_params.get("Samples", other_params.get("samples", None))
if samples_block is not None:
    if not isinstance(samples_block, dict):
        print(f"Error: 'Samples' in {PARAMETERS_YAML} must be a mapping (dict).", file=sys.stderr)
        sys.exit(1)
    for key, val in samples_block.items():
        if not re.fullmatch(r"pop\d+", str(key)):
            print(f"Error: samples key '{key}' must look like pop0, pop1, ...", file=sys.stderr)
            sys.exit(1)
        parameters[str(key)] = str(val)

DEFAULT_ANCESTOR_F = 0.2

# ---------- Load demes.yaml & derive sizes/speciation/migration/demography ----------
try:
    graph = demes.load(DEMES_YAML)
except Exception as e:
    print(f"Error loading {DEMES_YAML}: {e}", file=sys.stderr)
    sys.exit(1)

def _mapping_value(mapping, *keys):
    for key in keys:
        if isinstance(mapping, dict) and key in mapping:
            return mapping[key]
    return None

if deme_params:
    leaf_names = {d.name for d in leaf_demes(graph)}
    merged_ancestor_freqs = dict(ancestor_freqs or {})
    for name, cfg in deme_params.items():
        if not isinstance(cfg, dict):
            print(f"Error: Demes.{name} in {PARAMETERS_YAML} must be a mapping.", file=sys.stderr)
            sys.exit(1)
        freq = _mapping_value(cfg, "inversion_frequency", "InversionFrequency", "inv_freq")
        if freq is not None and str(name) not in leaf_names:
            merged_ancestor_freqs[str(name)] = str(freq)
    ancestor_freqs = merged_ancestor_freqs or None

try:
    pop_sizes_str, speciation_str, debug_info = build_speciation_from_demes(
        graph,
        ancestor_freqs=ancestor_freqs,
        default_F=DEFAULT_ANCESTOR_F,
    )
    parameters["popSizeVec"] = pop_sizes_str
    parameters["speciation"] = speciation_str
except (NotImplementedError, ValueError) as e:
    print(f"[speciation parser] {e}", file=sys.stderr)
    sys.exit(1)

if deme_params:
    freqs = []
    for i, leaf in enumerate(debug_info["leaf_order"]):
        cfg = deme_params.get(leaf, {})
        freq = _mapping_value(cfg, "inversion_frequency", "InversionFrequency", "inv_freq")
        if freq is not None:
            freqs.append(str(freq))
        samples = _mapping_value(cfg, "samples", "Samples")
        if samples is not None:
            if parameters.get("randomSample", "0").strip() == "1":
                print("Error: Demes.*.samples with standard/inverted counts requires RandomSample: 0.", file=sys.stderr)
                sys.exit(1)
            if not isinstance(samples, dict):
                print(f"Error: Demes.{leaf}.samples must be a mapping.", file=sys.stderr)
                sys.exit(1)
            standard = _mapping_value(samples, "standard", "Standard")
            inverted = _mapping_value(samples, "inverted", "Inverted")
            if standard is None or inverted is None:
                print(f"Error: Demes.{leaf}.samples must include standard and inverted.", file=sys.stderr)
                sys.exit(1)
            parameters[f"pop{i}"] = f"{standard} {inverted}"
    if freqs:
        if len(freqs) != len(debug_info["leaf_order"]):
            print("Error: Demes must provide inversion_frequency for every present-day deme or use legacy InversionFrequency.", file=sys.stderr)
            sys.exit(1)
        parameters["inv_freq"] = " ".join(freqs)

try:
    write_migration_matrices_from_demes(
        graph,
        debug_info["leaf_order"],
        debug_info["events"],
        [float(x) for x in parameters["inv_freq"].split()],
        float(parameters["inv_age"]),
    )
except Exception as e:
    print(f"Error writing {MIGRATION_JSON}: {e}", file=sys.stderr)
    sys.exit(1)

demog_str = build_demography_from_demes_full(
    graph,
    debug_info["leaf_order"],
    debug_info["events"]
)
parameters["demography"] = demog_str

def _extract_default_mig_rate_from_yaml(path):
    try:
        with open(path, "r") as _f:
            raw = yaml.safe_load(_f) or {}
        dflt = (raw.get("defaults") or {}).get("migration") or {}
        rate = dflt.get("rate", None)
        return float(rate) if rate is not None else None
    except Exception:
        return None

mig_rate = None
try:
    if graph.migrations and hasattr(graph.migrations[0], "rate"):
        mig_rate = float(graph.migrations[0].rate)
except Exception:
    mig_rate = None
if mig_rate is None:
    mig_rate = _extract_default_mig_rate_from_yaml(DEMES_YAML)
if mig_rate is not None:
    parameters["migRate"] = f"{mig_rate:g}"

ascii_tree = render_tree_ascii(graph, only_these_leaves=debug_info["leaf_order"])
with open(RUN_DETAILS, "w") as details:
    details.write("--------Parsed speciation tree (past -> present)--------\n\n")
    details.write(ascii_tree)
    details.write("\n\n-------------------Given parameters:-------------------\n\n")
    if TREE_OUTPUT_DIR:
        details.write(f"Tree output directory: {TREE_OUTPUT_DIR}\n\n")

# ---------- Validation helpers for sample arguments ----------
def _count_pops_from_graph(graph) -> int:
    return len(leaf_demes(graph))

def _ints_in_str(s: str):
    s = (s or "").strip()
    if not s:
        return []
    try:
        return [int(x) for x in s.split()]
    except ValueError:
        raise ValueError(f"Expected integers in '{s}'.")

def _collect_per_pop_strings(parameters: dict, pops: int, random_flag: str):
    pop_keys = [f"pop{i}" for i in range(pops)]
    if random_flag == "1":
        totals = []
        for key in pop_keys:
            if key not in parameters:
                raise ValueError(f"RandomSample==1: missing '{key}' sample count.")
            vals = _ints_in_str(parameters[key])
            if len(vals) != 1:
                raise ValueError(f"RandomSample==1: '{key}' must have exactly 1 integer, got {len(vals)}.")
            totals.append(str(vals[0]))
        return [" ".join(totals)]

    # random_flag == "0"
    per_pop = []
    for key in pop_keys:
        if key not in parameters:
            raise ValueError(f"RandomSample==0: missing per-pop sample string '{key}'.")
        v = parameters[key]
        ints = _ints_in_str(v)
        if len(ints) != 2:
            raise ValueError(f"RandomSample==0: '{key}' must have exactly 2 integers, got {len(ints)}.")
        per_pop.append(v)

    return per_pop

# ---------- Final assembly ----------
cpp_args_order_before_legacy_phi = [
    "seed","nruns","kingman_coal","drift_sim","msOutput",
    "popSizeVec","inv_freq","speciation","demography","inv_age",
    "migRate","BasesPerMorgan",
]
# Build the tail according to randomSample rule
pops = _count_pops_from_graph(graph)
random_flag = parameters.get("randomSample","0").strip()
per_pop_strings = _collect_per_pop_strings(parameters, pops, random_flag)

# Compose final argv list
legacy_phi_args = ["0", "0"] if smc_flag == "1" else [parameters["randPhi"], parameters["phi"]]
legacy_snp_args = (
    ["1 1 1e-6", "0", "0"]
    if smc_flag == "1"
    else [parameters["fixedSNPs"], parameters["randSNPs"], parameters["snpPositions"]]
)
args_list = (
    [parameters[k] for k in cpp_args_order_before_legacy_phi] +
    legacy_phi_args +
    [parameters["invRange"]] +
    legacy_snp_args +
    [parameters["randomSample"]] +
    per_pop_strings
)

args_list += [
    parameters["gc"],
    parameters["dr"],
    parameters["tractSize"],
    parameters["homo_gc"],
]

if smc_flag == "1":
    args_list += [
        parameters["hopInformation"],
    ]

try:
    process_env = os.environ.copy()
    process_env["LAICS_MIGRATION_JSON"] = MIGRATION_JSON
    process_env["LAICS_ADJUSTED_STANDARD_MIGRATION_JSON"] = ADJUSTED_STANDARD_MIGRATION_JSON
    process_env["LAICS_ADJUSTED_INVERTED_MIGRATION_JSON"] = ADJUSTED_INVERTED_MIGRATION_JSON
    process_env["LAICS_RUN_DETAILS"] = RUN_DETAILS
    if TREE_OUTPUT_DIR:
        process_env["LAICS_TREE_OUTPUT_DIR"] = str(TREE_OUTPUT_DIR)
    proc = subprocess.Popen(
        [EXECUTABLE] + args_list,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,
        env=process_env,
    )
    proc.stderr.reconfigure(newline="")
except FileNotFoundError:
    print(f"\nERROR: Executable not found at {EXECUTABLE}", file=sys.stderr)
    sys.exit(1)

stderr_lines = []
while True:
    ch = proc.stderr.read(1)
    if ch == "" and proc.poll() is not None:
        break
    if ch:
        print(ch, end="", flush=True)
        if smc_flag != "1":
            stderr_lines.append(ch)

if smc_flag != "1":
    with open("Output_log.txt", "w") as log_file:
        log_file.writelines(stderr_lines)

if proc.returncode != 0:
    print(f"\nExecutable exited with code {proc.returncode}", file=sys.stderr)
    # subprocess uses negative return codes when a signal terminates the
    # executable. Convert those to the conventional shell status (for
    # example, SIGKILL/-9 becomes 137) so local and Slurm callers reliably
    # see this run as failed.
    exit_code = proc.returncode if proc.returncode > 0 else 128 + abs(proc.returncode)
    raise SystemExit(exit_code)
