#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OMP_BIN="${OMP_BIN:-$ROOT/FSILBM3D}"
MPI_BIN="${MPI_BIN:-$ROOT/FSILBM3D_mpi}"
MPIRUN="${MPIRUN:-mpirun}"
mkdir -p "$ROOT/build-tests"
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
    local model="${3:-16}"
    local bcs="${4:-101 103 302 302 201 302}"
    cat > "$path" <<EOF
Parallel
2
EndParallel
FlowCondition
${is_cont} 1
0.005999 0.003
0 0.006
0.001 0.001 0.0005
20 1
0.02 0 0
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
1 ${model} 0 3
33 25 57
0.25 -4 -3 0
${bcs}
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
    local is_cont="$2"
    cat > "$path" <<EOF
Parallel
2
EndParallel
FlowCondition
${is_cont} 1
0.007999 0.004
0 0.008
0.001 0.001 0.001
20 1
0.02 0 0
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
1 16 0 3
33 33 29
0.5 -8 -8 0
101 103 302 302 201 302
0.17 0 0 0 0 0 0 0 0 0
=
2 16 0 3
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
1 2
0.13 0.07 5.0
ProbingSolid
2
1
21
ENDProbing
EOF
}

write_magtense_nested_inflow() {
    local path="$1"
    local is_cont="$2"
    cat > "$path" <<EOF
Parallel
2
EndParallel
FlowCondition
${is_cont} 1
0.007999 0.004
0 0.008
0.004 0.004 0.002
20 1
0.02 0 0
0 0 0 0
0 0 0
0 0 0
1 10
0 500
0 0.02
12 1e-3
1
ENDFlowCondition
FluidBlocks
2
1 16 0 3
33 33 29
0.5 -8 -8 0
101 103 302 302 201 302
0.17 0 0 0 0 0 0 0 0 0
=
2 16 0 3
25 25 49
0.25 -3 -3 0
0 0 0 0 201 0
0.17 0 0 0 0 0 0 0 0 0
ENDFluidBlocks
SolidBody
0.03
2 1
2 2 1 1
cilia.dat
3 2 16 2
1 1 1
1 1 1
1.2 0.3
2000 0.1
0 0
-1.0 0 0
2.25 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
0 0 0
ENDSolidBody
MagneticDipole
50 1 0 0
0 0 0.8660254
0.5 0 0
0 0.5 0
0.002 0 0 0 0
ENDMagneticDipole
MagneticSensor
3 6 1
1.0 1 0 0
2
-1.0 0.0 -0.25
1.25 0.0 -0.25
ENDMagneticSensor
MagneticOutput
0
0
1
ENDMagneticOutput
MagTense
1 1
6 1 3
150.0 1 0 0
1 1.15 1.15 1e-8 100
ENDMagTense
ProbingFluid
1 2
0.13 0.07 5.0
ProbingSolid
2
1
13
ENDProbing
EOF
}

prep_dir() {
    local dir="$1"
    mkdir -p "$dir"/DatBodySpan "$dir"/DatInfo "$dir"/DatBody "$dir"/DatFlow "$dir"/DatContinue "$dir"/DatMag
}

run_solver() {
    local dir="$1"
    local np="$2"
    if [[ "$np" -eq 0 ]]; then
        (cd "$dir" && OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE "$OMP_BIN" > run.log)
    else
        (cd "$dir" && OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE "$MPIRUN" "${MPI_EXTRA[@]}" -np "$np" "$MPI_BIN" > run.log)
    fi
}

compare_runs() {
    local ref="$1"
    local cand="$2"
    local label="$3"
    local tol_f64="$4"
    local tol_f32="$5"
    local is_restart="${6:-0}"
    local check_mean="${7:-1}"
    python3 - "$ref" "$cand" "$label" "$tol_f64" "$tol_f32" "$is_restart" "$check_mean" <<'PY'
import array, glob, math, os, re, struct, sys

ref, cand, label = sys.argv[1], sys.argv[2], sys.argv[3]
tol_f64, tol_f32 = float(sys.argv[4]), float(sys.argv[5])
is_restart, check_mean = int(sys.argv[6]), int(sys.argv[7])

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

def max_diff(a, b, what, tol):
    if len(a) != len(b):
        fail(f"{what} length mismatch: {len(a)} vs {len(b)}")
    d = max((abs(x - y) for x, y in zip(a, b)), default=0.0)
    if not math.isfinite(d) or d > tol:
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

def read_checkpoint_fin(path):
    with open(path, 'rb') as f:
        buf = f.read()
    nb, step, t = struct.unpack_from('<iid', buf, 0)
    off = 16
    fields = []
    for _ in range(nb):
        nx, ny, nz = struct.unpack_from('<3i', buf, off + 32)
        off += 44
        nbytes = 19 * nx * ny * nz * 8
        arr = array.array('d')
        arr.frombytes(buf[off:off + nbytes])
        fields.append(arr)
        off += nbytes
    return step, fields

fs_ref = parse_fieldstat(os.path.join(ref, 'run.log'))
fs_cand = parse_fieldstat(os.path.join(cand, 'run.log'))
d_fs = max_diff(fs_ref, fs_cand, 'FIELDSTAT', tol_f64)

# Compare sensors, probes, flux, tip node
# Note: Group*_lastNode.dat, FluidProbes_001.dat, FluidFlux.dat use E20.10 (10 significant digits -> ~1e-9 rounding)
sensor_files = sorted(os.path.relpath(p, cand) for p in glob.glob(os.path.join(cand, 'DatInfo', 'MagneticSensor_*.dat')))
group_files = sorted(os.path.relpath(p, cand) for p in glob.glob(os.path.join(cand, 'DatInfo', 'Group*_lastNode.dat')))
if not sensor_files or not group_files:
    fail("Missing MagneticSensor or Group lastNode files")
checks = [(rel.replace('\\', '/'), tol_f64) for rel in sensor_files] + [
    ('DatInfo/FluidProbes_001.dat', max(tol_f64, 1e-9)),
    ('DatInfo/FluidFlux.dat', max(tol_f64, 1e-9)),
] + [(rel.replace('\\', '/'), max(tol_f64, 1e-9)) for rel in group_files]
for rel, rt in checks:
    r = read_numeric_rows(os.path.join(ref, rel))
    c = read_numeric_rows(os.path.join(cand, rel))
    if not r or not c:
        fail(f"Empty file {rel}")
    if is_restart:
        r_cmp = r[-len(c):]
    else:
        r_cmp = r
    if len(r_cmp) != len(c):
        fail(f"{rel} row count mismatch: {len(r_cmp)} vs {len(c)}")
    d = max(abs(x - y) for rr, cc in zip(r_cmp, c) for x, y in zip(rr, cc))
    if d > rt:
        fail(f"{rel} max diff {d:.3e} > {rt:.3e}")

# Compare magnetic dipole snapshots
mag_files = sorted(glob.glob(os.path.join(cand, 'DatMag', 'MagDipoles_*.dat')))
if not mag_files:
    fail("No MagDipoles snapshot found")
d_mag = 0.0
for mf in mag_files:
    name = os.path.basename(mf)
    d_mag = max(d_mag, max_diff(read_flat_numbers(os.path.join(ref, 'DatMag', name)),
                                read_flat_numbers(mf), f'DatMag/{name}', tol_f64))

# Compare binary DatFlow (Flow*_b* and MeanFlow_b*)
patterns = ['Flow*_b*'] + (['MeanFlow_b*'] if check_mean else [])
d_flow = 0.0
d_mean = 0.0
for pat in patterns:
    cfiles = sorted(glob.glob(os.path.join(cand, 'DatFlow', pat)))
    if not cfiles:
        fail(f"No files matching {pat} in candidate")
    if not is_restart:
        rnames = sorted(os.path.basename(p) for p in glob.glob(os.path.join(ref, 'DatFlow', pat)))
        cnames = [os.path.basename(p) for p in cfiles]
        if rnames != cnames:
            fail(f"Flow file list mismatch for {pat}: {rnames} vs {cnames}")
    for cf in cfiles:
        name = os.path.basename(cf)
        rf = os.path.join(ref, 'DatFlow', name)
        if not os.path.exists(rf):
            fail(f"Missing reference flow file {name}")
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
        if pat.startswith('Mean'):
            d_mean = max(d_mean, d)
        else:
            d_flow = max(d_flow, d)
        if d > tol_f32:
            fail(f"{name} max diff {d:.3e} > {tol_f32:.3e}")

# Compare final checkpoint fIn arrays
r_ckpts = sorted(p for p in glob.glob(os.path.join(ref, 'DatContinue', 'continue*')) if os.path.basename(p) != 'continue')
c_ckpts = sorted(p for p in glob.glob(os.path.join(cand, 'DatContinue', 'continue*')) if os.path.basename(p) != 'continue')
if not r_ckpts or not c_ckpts:
    fail("Missing checkpoint files")
rs, rf_list = read_checkpoint_fin(r_ckpts[-1])
cs, cf_list = read_checkpoint_fin(c_ckpts[-1])
if rs != cs or len(rf_list) != len(cf_list):
    fail(f"Checkpoint mismatch: step {rs} vs {cs}, blocks {len(rf_list)} vs {len(cf_list)}")
d_fin = max(max_diff(x, y, f'checkpoint fIn block {i+1}', tol_f64) for i, (x, y) in enumerate(zip(rf_list, cf_list)))

print(f"PASS [{label}]: fieldstat={d_fs:.3e}, flow={d_flow:.3e}, mean={d_mean:.3e}, fIn={d_fin:.3e}, mag={d_mag:.3e}")
PY
}

echo "=== Case A: Single-block non-zero inflow MRT-LES (model 16) + MeanFlow + Sensors + Probes + Flux ==="
REF_A="$WORK/caseA_omp"
prep_dir "$REF_A"
write_cilia_mesh "$REF_A/cilia.dat" 20 10.0
write_single_inflow "$REF_A/inFlow.dat" 0
run_solver "$REF_A" 0

for np in 1 2 3; do
    RUN_A="$WORK/caseA_np${np}"
    prep_dir "$RUN_A"
    cp "$REF_A/cilia.dat" "$REF_A/inFlow.dat" "$RUN_A/"
    run_solver "$RUN_A" "$np"
    compare_runs "$REF_A" "$RUN_A" "CaseA_np${np}_vs_omp" 1e-12 1e-9 0 1
done

echo "=== Case B: Single-block cross-rank restarts (np=2->3 and np=3->1) with MeanFlow ==="
CKPT_A2="$(ls -1 "$WORK/caseA_np2/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
CKPT_A3="$(ls -1 "$WORK/caseA_np3/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
for pair in "2 3 $CKPT_A2" "3 1 $CKPT_A3"; do
    read -r src dst ckpt <<< "$pair"
    RUN_B="$WORK/caseB_${src}to${dst}"
    prep_dir "$RUN_B"
    cp "$REF_A/cilia.dat" "$RUN_B/"
    write_single_inflow "$RUN_B/inFlow.dat" 1
    cp "$ckpt" "$RUN_B/DatContinue/continue"
    run_solver "$RUN_B" "$dst"
    compare_runs "$WORK/caseA_np${dst}" "$RUN_B" "CaseB_restart_${src}to${dst}" 1e-12 1e-9 1 1
done

echo "=== Case C: 2-level nested MRT-LES non-zero inflow (MPI=0 vs np=1,2,3) ==="
REF_C="$WORK/caseC_omp"
prep_dir "$REF_C"
write_cilia_mesh "$REF_C/cilia.dat" 20 10.0
write_nested_inflow "$REF_C/inFlow.dat" 0
run_solver "$REF_C" 0

for np in 1 2 3; do
    RUN_C="$WORK/caseC_np${np}"
    prep_dir "$RUN_C"
    cp "$REF_C/cilia.dat" "$REF_C/inFlow.dat" "$RUN_C/"
    run_solver "$RUN_C" "$np"
    compare_runs "$REF_C" "$RUN_C" "CaseC_nested_np${np}_vs_omp" 1e-12 1e-9 0 1
done

echo "=== Case D: 2-level nested cross-rank restarts (np=2->3, np=3->1, np=3->OMP) ==="
CKPT_C2="$(ls -1 "$WORK/caseC_np2/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
CKPT_C3="$(ls -1 "$WORK/caseC_np3/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
for pair in "2 3 $CKPT_C2" "3 1 $CKPT_C3" "3 0 $CKPT_C3"; do
    read -r src dst ckpt <<< "$pair"
    RUN_D="$WORK/caseD_nested_${src}to${dst}"
    prep_dir "$RUN_D"
    cp "$REF_C/cilia.dat" "$RUN_D/"
    write_nested_inflow "$RUN_D/inFlow.dat" 1
    cp "$ckpt" "$RUN_D/DatContinue/continue"
    run_solver "$RUN_D" "$dst"
    if [[ "$dst" -eq 0 ]]; then
        compare_runs "$REF_C" "$RUN_D" "CaseD_nested_${src}toOMP" 1e-12 1e-9 1 1
    else
        compare_runs "$WORK/caseC_np${dst}" "$RUN_D" "CaseD_nested_${src}to${dst}" 1e-12 1e-9 1 1
    fi
done

echo "=== Case E: WALE (model 14) + halfway wall (203) restart & legacy trailer-free checkpoint ==="
REF_E="$WORK/caseE_wale_np2"
prep_dir "$REF_E"
write_cilia_mesh "$REF_E/cilia.dat" 20 10.0
write_single_inflow "$REF_E/inFlow.dat" 0 14 "301 301 302 302 203 302"
run_solver "$REF_E" 2

CKPT_E="$(ls -1 "$REF_E/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
RUN_E="$WORK/caseE_wale_2to3"
prep_dir "$RUN_E"
cp "$REF_E/cilia.dat" "$RUN_E/"
write_single_inflow "$RUN_E/inFlow.dat" 1 14 "301 301 302 302 203 302"
cp "$CKPT_E" "$RUN_E/DatContinue/continue"
run_solver "$RUN_E" 3
compare_runs "$REF_E" "$RUN_E" "CaseE_WALE_halfway_2to3" 1e-12 1e-9 1 1

# Truncate the FLUID-EXT-V1 trailer from CKPT_C3 and verify legacy restart succeeds cleanly
RUN_LEG="$WORK/caseE_legacy_nested"
prep_dir "$RUN_LEG"
cp "$REF_C/cilia.dat" "$RUN_LEG/"
write_nested_inflow "$RUN_LEG/inFlow.dat" 1
python3 - "$CKPT_C3" "$RUN_LEG/DatContinue/continue" <<'PY'
import sys
data = open(sys.argv[1], 'rb').read()
idx = data.rfind(b'FLUID-EXT-V1    ')
if idx <= 0:
    raise SystemExit("FAIL: FLUID-EXT-V1 marker not found in checkpoint")
open(sys.argv[2], 'wb').write(data[:idx])
PY
run_solver "$RUN_LEG" 2
grep -q 'legacy checkpoint' "$RUN_LEG/run.log" || { echo "FAIL [CaseE_legacy]: missing legacy checkpoint log message" >&2; exit 1; }
grep -q 'FIELDSTAT' "$RUN_LEG/run.log" || { echo "FAIL [CaseE_legacy]: run did not finish" >&2; exit 1; }
echo "PASS [CaseE_legacy_nested]: truncated FLUID-EXT-V1 checkpoint restarted cleanly"

echo "=== Case F: 2-cilia MagTense (interact_mode=1, mu_r=1.15, grad_force=1, Mode 3, stride=3) nested (MPI=0 vs np=1,2,3) ==="
REF_F="$WORK/caseF_mt_omp"
prep_dir "$REF_F"
write_cilia_mesh "$REF_F/cilia.dat" 12 10.0
write_magtense_nested_inflow "$REF_F/inFlow.dat" 0
run_solver "$REF_F" 0

for np in 1 2 3; do
    RUN_F="$WORK/caseF_mt_np${np}"
    prep_dir "$RUN_F"
    cp "$REF_F/cilia.dat" "$REF_F/inFlow.dat" "$RUN_F/"
    run_solver "$RUN_F" "$np"
    compare_runs "$REF_F" "$RUN_F" "CaseF_magtense_nested_np${np}_vs_omp" 1e-12 1e-6 0 1
done

echo "=== Case G: 2-cilia MagTense mid-stride nested cross-rank restarts (np=2->3, np=3->1) ==="
CKPT_F2="$(ls -1 "$WORK/caseF_mt_np2/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
CKPT_F3="$(ls -1 "$WORK/caseF_mt_np3/DatContinue"/continue* | grep -v '/continue$' | sort | head -n 1)"
for pair in "2 3 $CKPT_F2" "3 1 $CKPT_F3"; do
    read -r src dst ckpt <<< "$pair"
    RUN_G="$WORK/caseG_mt_${src}to${dst}"
    prep_dir "$RUN_G"
    cp "$REF_F/cilia.dat" "$RUN_G/"
    write_magtense_nested_inflow "$RUN_G/inFlow.dat" 1
    cp "$ckpt" "$RUN_G/DatContinue/continue"
    run_solver "$RUN_G" "$dst"
    compare_runs "$WORK/caseF_mt_np${dst}" "$RUN_G" "CaseG_magtense_restart_${src}to${dst}" 1e-12 1e-6 1 1
done

echo "All MPI magnetic cilia checks PASSED."
