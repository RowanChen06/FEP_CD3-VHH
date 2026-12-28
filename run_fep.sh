#!/usr/bin/env bash
# 读取仓库根目录的服务器配置，检查软件，或在本机启动指定 Framework 的单个阶段。
# 第 2、3、10 步用 --suggest 生成建议，--check-review 只读验表。--run 执行对应阶段。
# 第 11 步把写输入、Amber 端点验证和 FEP 生产分开。--prepare 不启动模拟。
set -eo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
config="${FEP_CONFIG:-$root/server.env}"
if [[ -z ${FEP_CONFIG:-} && -f "$root/server.local.env" ]]; then
    config="$root/server.local.env"
fi
usage() {
    cat <<'EOF'
用法
  ./run_fep.sh doctor
  ./run_fep.sh <Framework目录名> <0-9> --design ID [--system VHH] --dry-run
  ./run_fep.sh <Framework目录名> <0-9> --all --dry-run
  ./run_fep.sh <Framework目录名> 1 --all --select-only
  ./run_fep.sh <Framework目录名> 2 --all --suggest
  ./run_fep.sh <Framework目录名> 2 --all --check-review
  ./run_fep.sh <Framework目录名> 3 --all --suggest [--ph 7.35]
  ./run_fep.sh <Framework目录名> 3 --all --check-review [--ph 7.35]
  ./run_fep.sh <Framework目录名> 4 --all --dry-run  # 读取 simulation_config.toml
  ./run_fep.sh <Framework目录名> <1-9> --all --status --verify-all
  ./run_fep.sh <Framework目录名> <5|7|8> --all --gpus 0,2 --jobs 2 --dry-run
  ./run_fep.sh <Framework目录名> 10 --all --dry-run
  ./run_fep.sh <Framework目录名> 10 --comparison ID --check-inputs
  ./run_fep.sh <Framework目录名> 10 --all --suggest
  ./run_fep.sh <Framework目录名> 10 --all --check-review
  ./run_fep.sh <Framework目录名> 11 --all --dry-run
  ./run_fep.sh <Framework目录名> 11 --comparison ID --check-inputs
  ./run_fep.sh <Framework目录名> 11 --comparison ID --prepare
  ./run_fep.sh <Framework目录名> 11 --comparison ID --validate
  ./run_fep.sh <Framework目录名> 11 --comparison ID --run
每次只运行指定步骤。用 --help 查看每步的参数。
EOF
}
case "${1:-}" in ""|-h|--help) usage; exit 0;; esac
[[ -r "$config" ]] || { echo "无法读取服务器配置 $config" >&2; exit 2; }
# shellcheck disable=SC1090
source "$config"
mode=preview
if [[ $1 == doctor ]]; then
    mode=doctor
else
    [[ $1 != */* && -f "$root/$1/design_manifest.csv" ]] || { usage; exit 2; }
    framework="$root/$1"
    entries=(0_initial_CIF/prepare_sources.py 1_ecto_CIF/prepare_ecto.py
             2_pdb/cif_to_pdb.py 3_leap_pdb/prepare_leap_pdb.py 4_build/run_leap_build.py
             5_constrained_minimization/minimize.py 6_min_check/check_min.py 7_heating/heat.py
             8_npt_equilibration/equilibrate.py 9_endpoint_check/check_endpoint.py
             10_hybrid_topology/build_hybrid.py 11_window_eq_prod/prepare_windows.py)
    [[ ${2:-} =~ ^([0-9]|10|11)$ ]] || { usage; exit 2; }
    stage=$2
    entry="$framework/${entries[$stage]}"
    shift 2
    for arg in "$@"; do
        if [[ $arg == --run || $arg == --check-only || $arg == --select-only ]]; then mode=execute; fi
        if [[ $arg == --suggest && $stage == 3 ]]; then mode=suggest; fi
        if [[ ( $stage == 2 || $stage == 10 ) && ( $arg == --suggest || $arg == --check-review ) ]]; then mode=execute; fi
        if [[ $stage == 11 && $arg == --validate ]]; then mode=execute; fi
    done
fi

if [[ $mode == doctor || $mode == suggest || ( $mode == execute && ( ( $stage -ge 4 && $stage -le 8 ) || $stage == 10 || $stage == 11 ) ) ]]; then
    if [[ -n $AMBER_ENV && -r $AMBER_ENV ]]; then
        # shellcheck disable=SC1090
        source "$AMBER_ENV"
    elif [[ -n $AMBER_ENV && $mode == execute && $stage != 10 ]]; then
        echo "找不到 $AMBER_ENV，请检查 server.env 或显式设置 AMBER_ENV 为空。" >&2
        exit 2
    fi
    export PATH="$FEP_AMBER_BIN:$FEP_CONDA_PREFIX/bin:$PATH"
    export LD_LIBRARY_PATH="$FEP_AMBER_LIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
set -u
if [[ $mode == doctor ]]; then
    echo "服务器 $FEP_SERVER，配置 $config"
    echo "AMBERHOME=$AMBERHOME，允许的 GPU=$FEP_GPU_IDS，CPU 并发=$FEP_CPU_JOBS"
    missing=0
    for key in FEP_PYTHON FEP_MPIRUN TLEAP CPPTRAJ PMEMD_MIN PMEMD FEP_NVIDIA_SMI; do
        value=${!key}
        if command -v -- "$value" >/dev/null; then
            echo "可用  $key=$value"
        else
            echo "未找到  $key=$value"
            missing=1
        fi
    done
    echo "第 12 步计划使用的 AmberTools 工具，仅检查路径，不影响第 11 步"
    for tool in edgembar edgembar-amber2dats.py; do
        if tool_path=$(command -v -- "$tool"); then
            echo "可用  $tool_path"
        else
            echo "未找到  $tool，后续分析前请核对 AmberTools 环境"
        fi
    done
    echo "HIS 建议 pH=${FEP_HIS_PH:-7.35}，以下工具只用于 --suggest"
    for tool in "${PROPKA:-propka3}" "${REDUCE:-reduce}"; do
        if command -v -- "$tool" >/dev/null; then
            echo "可用  $tool"
        else
            echo "未找到  $tool（仅影响 HIS 建议）"
        fi
    done
    if [[ -n ${REDUCE_HET_DICT:-} && ! -r $REDUCE_HET_DICT ]]; then
        echo "不可读  $REDUCE_HET_DICT（仅影响 HIS 建议）"
    fi
    for path in "$AMBER_ENV" "$FEP_AMBER_LIB"; do
        [[ -z $path || -r $path ]] || { echo "不可读  $path"; missing=1; }
    done
    "$FEP_PYTHON" -B - "$root" "$FEP_AMBER_DAT" <<'PY' || missing=1
import os
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
from leap_build.config import load_config
from md_workflow.config import dynamics, endpoint, review, rounds
from md_workflow.trajectory import reader
from hybrid_topology.config import load as hybrid_config, runtime
from window_sampling.config import load as window_config, labels

steps = rounds()
checks = review()
times = dynamics()
endpoint()
reader()
print("第 5 步", " → ".join(f"{p['restraint_wt']:g} / {p['maxcyc']} 步" for p in steps.values()))
print(f"第 6 步 GMAX 复核阈值 {checks['gmax_review']:g}，第 7–8 步累计 {times['npt3']['end_ps']:g} ps")
cfg = load_config()
print(f"第 4 步 {cfg.solvation}，中和后添加 {cfg.salt_molarity:g} M {cfg.salt}")
missing = False
hybrid = hybrid_config()
windows = window_config()
print(f"第 11 步 FEP / MBAR，等电荷 {len(labels(windows))} 个窗口，变电荷 {len(labels(windows, 1))} 个窗口，{windows['windows']['replicas']} 个重复。Amber 26 功能由 --validate 实测。")
print(f"离子筛选取 npt3 最后 {hybrid['tail_ps']:g} ps，{hybrid['contact_angstrom']:g} Å 内同一伙伴占比 ≥ {hybrid['stable_fraction']:.0%} 或连续跨度 ≥ {hybrid['stable_span_ps']:g} ps 时排除")
print(f"第 10 步净电荷策略 {hybrid['mode']}，物理投影单点 {hybrid['single_point']}，并发 {os.environ.get('FEP_HYBRID_JOBS','1')}")
try:
    print("第 10 步依赖", runtime(hybrid["single_point"]))
except RuntimeError as exc:
    print(exc, file=sys.stderr)
    missing = True
for name in cfg.sources:
    path = Path(sys.argv[2]) / "leap" / "cmd" / name
    if not (path.is_file() and os.access(path, os.R_OK)):
        print(f"不可读  {path}")
        missing = True
sys.exit(int(missing))
PY
    "$FEP_PYTHON" -B -c 'import sys, gemmi; print("Python",sys.version.split()[0],"Gemmi",gemmi.__version__)' || missing=1
    "$FEP_NVIDIA_SMI" --query-gpu=index,name,uuid,memory.total,memory.used,utilization.gpu,driver_version \
        --format=csv || missing=1
    exit "$missing"
fi
if ! command -v -- "$FEP_PYTHON" >/dev/null; then
    if [[ $mode == preview ]]; then
        FEP_PYTHON=python3
    else
        echo "找不到 $FEP_PYTHON。请检查配置或设置 FEP_PYTHON。" >&2
        exit 2
    fi
fi
exec "$FEP_PYTHON" -B "$entry" "$@"
