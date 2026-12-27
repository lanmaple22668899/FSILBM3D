#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OMP_BIN="${OMP_BIN:-$ROOT/FSILBM3D}"
MPI_BIN="${MPI_BIN:-$ROOT/FSILBM3D_mpi}"
MPIRUN="${MPIRUN:-mpirun}"
WORK="$(mktemp -d "$ROOT/build-tests/mpi_cilia.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

if [[ ! -x "$OMP_BIN" || ! -x "$MPI_BIN" ]]; then
    echo "Missing executables: $OMP_BIN or $MPI_BIN" >&2
    exit 1
fi

MPI_EXTRA=()
if "$MPIRUN" --help 2>&1 | grep -q -- '--oversubscribe'; then
    MPI_EXTRA+=(--oversubscribe)
fi

write_cilia_mesh() {
    local path="$1"
    local n_el="$2"
    local length="$3"
    python3 - "$path" "$n_el" "$length" <<'PY'
import sys
path, n_el, length = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
n_nd = n_el + 1
with open(path, 'w') as f:
    f.write("Frame3D\n")
    f.write(f"{n_nd} {n_el} 1\n")
    f.write("POINT\n")
    f.write(f"{n_nd} X Y Z Lspan Rspan dirX dirY dirZ\n")
    for i in range(n_nd):
        z = length * i / n_el
        f.write(f"{i+1} 0 0 {z:.12f} 0 1 1 0 0\n")
    f.write("ELEMENT\n")
    f.write(f"{n_el} I J K NT MAT Nspan\n")
    for i in range(n_el):
        f.write(f"{i+1} {i+1} {i+2} {i+2} 2 1 1\n")
    f.write("BOUNDARY\n")
    f.write("1 NODE_6DOF\n")
    f.write("1 1 1 1 1 1 1\n")
    f.write("MATERIAL\n")
    f.write("1 E G A RHO GAMMA JT IY IZ\n")
    f.write("1 8 3.076923076923077 0.7853981633974483 1.2 0 0.09817477042468103 0.04908738521234052 0.04908738521234052\n")
    f.write("END\n")
PY
}

write_single_inflow() {
    local path="$1"
    local is_cont="$2"
    cat > "$path" <<EOF
Parallel
2
EndParallel
FlowCondition
${is_cont} 1
0.002999 0.0015
0 0.003
1 0.0005 0.0005
20 1
0 0 0
0 0 0 0
0 0 0
0 0 0
1 10
1 500
5 0.02
12 1e-3
1
ENDFlowCondition
FluidBlocks
1
1 16 0 1
33 25 57
0.25 -4 -3 0
101 103 302 302 201 302
0.17 0 0 0 0 0 0 0 0 0
ENDFluidBlocks
SolidBody
0.03
1 1
1 1 1 1
cilia.dat
3 2 32 2
1 1 1
1 1 1
1.2 0.3
20000 0.1
0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
ENDSolidBody
MagneticDipole
100 1 0 0
0 0 0.8660254
0.5 0 0
0 0.5 0
0.002 0 0 0 0
ENDMagneticDipole
MagneticSensor
2 4 32
1.0 1 0 0
1
0.13 0.07 -0.25
ENDMagneticSensor
MagneticOutput
0
0
1
ENDMagneticOutput
ProbingFluid
1 1
0.13 0.07 5.0
ProbingSolid
2
1
21
ENDProbing
EOF
}

write_nested_inflow() {
    local path="$1"
    cat > "$path" <<'EOF'
Parallel
2
EndParallel
FlowCondition
0 1
0.003999 0.004
0 0.004
1 0.001 0.001
20 1
0 0 0
0 0 0 0
0 0 0
0 0 0
1 10
1 500
5 0.02
12 1e-3
1
ENDFlowCondition
FluidBlocks
2
1 1 0 0
33 33 29
0.5 -8 -8 0
101 103 302 302 201 302
0 0 0 0 0 0 0 0 0 0
=
2 16 0 0
25 25 49
0.25 -3 -3 0
0 0 0 0 201 0
0.17 0 0 0 0 0 0 0 0 0
ENDFluidBlocks
SolidBody
0.03
1 1
1 1 1 1
cilia.dat
3 2 32 2
1 1 1
1 1 1
1.2 0.3
20000 0.1
0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
ENDSolidBody
MagneticDipole
100 1 0 0
0 0 0.8660254
0.5 0 0
0 0.5 0
0.002 0 0 0 0
ENDMagneticDipole
MagneticSensor
2 4 32
1.0 1 0 0
1
0.13 0.07 -0.25
ENDMagneticSensor
MagneticOutput
0
0
1
ENDMagneticOutput
ProbingFluid
1 1
0.13 0.07 5.0
ProbingSolid
2
1
21
ENDProbing
EOF
}

prep_dir() {
    local dir="$1"
    mkdir -p "$dir"/DatBodySpan "$dir"/DatInfo "$dir"/DatBody "$dir"/DatFlow "$dir"/DatContinue "$dir"/DatMag
}

compare_runs() {
    local ref="$1"
    local cand="$2"
    local label="$3"
    local tol="$4"
    local check_flow="${5:-1}"
    local check_full_history="${6:-1}"
    python3 - "$ref" "$cand" "$label" "$tol" "$check_flow" "$check_full_history" <<'PY'
import glob, os, re, struct, sys
import array

ref, cand, label, tol, check_flow, check_full = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])

def fail(msg):
    raise SystemExit(f"FAIL [{label}]: {msg}")

def parse_fieldstat(path):
    vals = []
    with open(path) as f:
        for line in f:
            m = re.search(r'FIELDSTAT\s+\S+\s+\S+\s+([-+0-9.eE]+)', line)
            if m:
                vals.append(float(m.group(1)))
    if not vals:
        fail(f"No FIELDSTAT entries in {path}")
    return vals

def max_diff(a, b, what):
    if len(a) != len(b):
        fail(f"{what} length mismatch: {len(a)} vs {len(b)}")
    d = max((abs(x - y) for x, y in zip(a, b)), default=0.0)
    if d > tol:
        fail(f"{what} max diff {d:.3e} > {tol:.3e}")
    return d

def read_numeric_rows(path):
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(('VARIABLES', 'ZONE', 'TITLE')):
                continue
            rows.append([float(x) for x in s.split()])
    return rows

def read_flat_numbers(path):
    vals = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(('VARIABLES', 'ZONE', 'TITLE')):
                continue
            vals.extend(float(x) for x in s.split())
    return vals

fs_ref = parse_fieldstat(os.path.join(ref, 'run.log'))
fs_cand = parse_fieldstat(os.path.join(cand, 'run.log'))
d_fs = max_diff(fs_ref, fs_cand, 'FIELDSTAT')

# Compare last row or full history for sensors, probes, flux, tip node
for rel in ['DatInfo/MagneticSensor_001.dat', 'DatInfo/FluidProbes_001.dat', 'DatInfo/FluidFlux.dat', 'DatInfo/Group001_lastNode.dat']:
    r = read_numeric_rows(os.path.join(ref, rel))
    c = read_numeric_rows(os.path.join(cand, rel))
    if not r or not c:
        fail(f"Empty file {rel}")
    if check_full:
        if len(r) != len(c):
            fail(f"{rel} row count mismatch: {len(r)} vs {len(c)}")
        d = max(abs(x - y) for rr, cc in zip(r, c) for x, y in zip(rr, cc))
    else:
        d = max(abs(x - y) for x, y in zip(r[-1], c[-1]))
    if d > tol:
        fail(f"{rel} max diff {d:.3e} > {tol:.3e}")

# Compare latest magnetic dipole snapshot
mag_files = sorted(glob.glob(os.path.join(cand, 'DatMag', 'MagDipoles_*.dat')))
if not mag_files:
    fail("No MagDipoles snapshot found")
latest_mag = os.path.basename(mag_files[-1])
d_mag = max_diff(read_flat_numbers(os.path.join(ref, 'DatMag', latest_mag)),
                 read_flat_numbers(os.path.join(cand, 'DatMag', latest_mag)),
                 f'DatMag/{latest_mag}')

# Compare binary DatFlow files (float32, header: 4 int32 + 4 float64)
d_flow = 0.0
if check_flow:
    flow_files = sorted(glob.glob(os.path.join(ref, 'DatFlow', 'Flow*_b*')))
    if not flow_files:
        fail("No DatFlow files found in reference")
    for rf in flow_files:
        name = os.path.basename(rf)
        cf = os.path.join(cand, 'DatFlow', name)
        if not os.path.exists(cf):
            fail(f"Missing flow file {name}")
        with open(rf, 'rb') as f1, open(cf, 'rb') as f2:
            b1, b2 = f1.read(), f2.read()
        if len(b1) != len(b2):
            fail(f"Flow file size mismatch for {name}: {len(b1)} vs {len(b2)}")
        h1 = struct.unpack('<4i4d', b1[:48])
        h2 = struct.unpack('<4i4d', b2[:48])
        if h1[:4] != h2[:4] or max(abs(h1[i] - h2[i]) for i in range(4, 8)) > 1e-12:
            fail(f"Flow header mismatch for {name}: {h1} vs {h2}")
        a1 = array.array('f'); a1.frombytes(b1[48:])
        a2 = array.array('f'); a2.frombytes(b2[48:])
        d = max((abs(x - y) for x, y in zip(a1, a2)), default=0.0)
        d_flow = max(d_flow, d)
        if d > max(tol, 1e-6):
            fail(f"Flow field {name} max diff {d:.3e}")

print(f"PASS [{label}]: fieldstat={d_fs:.3e}, mag={d_mag:.3e}, flow={d_flow:.3e}")
PY
}

echo "=== Case A: Single-block MRT-LES (model 16) + MagneticSensor + MagneticOutput + Probes + Flux ==="
REF_A="$WORK/caseA_omp"
prep_dir "$REF_A"
write_cilia_mesh "$REF_A/cilia.dat" 20 10.0
write_single_inflow "$REF_A/inFlow.dat" 0
(cd "$REF_A" && "$OMP_BIN" > run.log)

for np in 1 2 3; do
    RUN_A="$WORK/caseA_np${np}"
    prep_dir "$RUN_A"
    cp "$REF_A/cilia.dat" "$REF_A/inFlow.dat" "$RUN_A/"
    (cd "$RUN_A" && "$MPIRUN" "${MPI_EXTRA[@]}" -np "$np" "$MPI_BIN" > run.log)
    compare_runs "$REF_A" "$RUN_A" "CaseA_np${np}_vs_omp" 1e-11 1 1
done

echo "=== Case B: Variable-rank MPI checkpoint restart (np=2 step 3 -> np=3 step 6) ==="
RUN_B="$WORK/caseB_restart_np3"
prep_dir "$RUN_B"
cp "$REF_A/cilia.dat" "$RUN_B/"
write_single_inflow "$RUN_B/inFlow.dat" 1
CKPT="$WORK/caseA_np2/DatContinue/continue0000000150"
if [[ ! -f "$CKPT" ]]; then
    CKPT="$(ls -1 "$WORK/caseA_np2/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
fi
cp "$CKPT" "$RUN_B/DatContinue/continue"
(cd "$RUN_B" && "$MPIRUN" "${MPI_EXTRA[@]}" -np 3 "$MPI_BIN" > run.log)
compare_runs "$WORK/caseA_np1" "$RUN_B" "CaseB_restart_np2_to_np3" 1e-11 0 0

echo "=== Case C: 2-level nested multi-block refinement with magnetic cilium (np=1 vs np=2) ==="
REF_C="$WORK/caseC_np1"
prep_dir "$REF_C"
write_cilia_mesh "$REF_C/cilia.dat" 20 10.0
write_nested_inflow "$REF_C/inFlow.dat"
(cd "$REF_C" && "$MPIRUN" "${MPI_EXTRA[@]}" -np 1 "$MPI_BIN" > run.log)

RUN_C="$WORK/caseC_np2"
prep_dir "$RUN_C"
cp "$REF_C/cilia.dat" "$REF_C/inFlow.dat" "$RUN_C/"
(cd "$RUN_C" && "$MPIRUN" "${MPI_EXTRA[@]}" -np 2 "$MPI_BIN" > run.log)
compare_runs "$REF_C" "$RUN_C" "CaseC_nested_np2_vs_np1" 1e-11 0 1

echo "All MPI magnetic cilia checks PASSED."
