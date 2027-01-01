#!/usr/bin/env bash
# setup 为其他机器生成本地配置。setup --his 检查依赖，只有加 --install 才补缺。doctor 只读体检。
# 第 8 步 --extend 为可选续跑。第 2、3、9、10 步用 --check-review 只读验表。
# 第 11 步把写输入、Amber 端点验证和 FEP 生产分开。--prepare 不启动模拟。
set -eo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
env_dir="$root/environment"
prepare="$env_dir/prepare_environment.py"
usage() {
    cat <<'EOF'
用法
  ./run_fep.sh --list-frameworks                 # 按设计清单列出框架，无需激活 Amber
  ./run_fep.sh doctor [--strict]                  # 只读体检，严格模式将规格不符也视为失败
  ./run_fep.sh doctor --his                       # 只查第 3 步建议工具和字典，无需 GPU
  ./run_fep.sh setup --his [--dry-run]           # 先检查，列出缺项和安装目录，不写文件
  ./run_fep.sh setup --his --install             # 重新检查，只将缺项补到 FEP_USER_TOOLS
  ./run_fep.sh setup --amberhome DIR --conda-prefix DIR [--conda-sh FILE] [--user-tools DIR]
                     [--gpu-ids auto] [--cpu-jobs 4] [--dry-run]
  ./run_fep.sh <Framework目录名> <0-9> --design ID [--system VHH] --dry-run
  ./run_fep.sh <Framework目录名> <0-9> --all --dry-run
  ./run_fep.sh <Framework目录名> 1 --all --select-only
  ./run_fep.sh <Framework目录名> 2 --all --suggest
  ./run_fep.sh <Framework目录名> 2 --all --check-review
  ./run_fep.sh <Framework目录名> 3 --all --suggest [--ph 7.35]
  ./run_fep.sh <Framework目录名> 3 --all --check-review [--ph 7.35]
  ./run_fep.sh <Framework目录名> 4 --all --dry-run  # 读取 config/simulation_config.toml
  ./run_fep.sh <Framework目录名> <1-9> --all --status --verify-all
  ./run_fep.sh <Framework目录名> <5|7|8> --all --gpus 0,2 --jobs 2 --dry-run
  ./run_fep.sh <Framework目录名> 8 --extend --design ID --system CD3-VHH --suggest
  ./run_fep.sh <Framework目录名> 8 --extend --help   # 确认计划后按端点续跑或仅导出
  ./run_fep.sh <Framework目录名> 9 --design ID --system CD3-VHH --extension ext01_2ns --run
  ./run_fep.sh <Framework目录名> 9 --design ID --system CD3-VHH --check-review
  ./run_fep.sh <Framework目录名> 10 --all --dry-run
  ./run_fep.sh <Framework目录名> 10 --comparison ID --check-inputs
  ./run_fep.sh <Framework目录名> 10 --all --suggest-sidechains
  ./run_fep.sh <Framework目录名> 10 --all --check-sidechains
  ./run_fep.sh <Framework目录名> 10 --all --suggest-solvent-ions
  ./run_fep.sh <Framework目录名> 10 --all --check-solvent-ions [--verify-all]
  ./run_fep.sh <Framework目录名> 10 --all --suggest
  ./run_fep.sh <Framework目录名> 10 --all --check-review
  ./run_fep.sh <Framework目录名> 10 --comparison ID --run
  第 10、11 步用同一 --batch 名称，默认 sidechain_v1，旧结果保留在原路径。
  ./run_fep.sh <Framework目录名> 11 --all --dry-run
  ./run_fep.sh <Framework目录名> 11 --comparison ID --check-inputs
  ./run_fep.sh <Framework目录名> 11 --comparison ID --prepare
  ./run_fep.sh <Framework目录名> 11 --comparison ID --validate
  ./run_fep.sh <Framework目录名> 11 --comparison ID --run
每次只运行指定步骤。用 --help 查看每步的参数。
EOF
}
case "${1:-}" in
    ""|-h|--help) usage; exit 0 ;;
    --list-frameworks)
        shift
        exec python3 -B "$prepare" list-frameworks "$@"
        ;;
    setup)
        umask 077
        # 换机生成配置只用系统 Python。检查与补装 HIS 必须使用项目自己的解释器。
        his_setup=0
        for arg in "$@"; do
            case "$arg" in
                --help|-h) exec python3 -B "$prepare" setup --help ;;
                --his) his_setup=1 ;;
            esac
        done
        if (( ! his_setup )); then exec python3 -B "$prepare" "$@"; fi
        export PYTHONDONTWRITEBYTECODE=1
        ;;
esac

config="${FEP_CONFIG:-$env_dir/server.env}"
if [[ -z ${FEP_CONFIG:-} ]]; then
    if [[ -f "$env_dir/server.local.env" ]]; then
        config="$env_dir/server.local.env"
    elif [[ -f "$root/server.local.env" ]]; then
        # 兼容旧工作树中未纳入 Git 的本机配置，不自动移动用户文件。
        config="$root/server.local.env"
        echo "沿用根目录的 server.local.env，建议将它移到 environment/。" >&2
    fi
fi
if [[ $config != /* ]]; then config="$PWD/$config"; fi
# 本机只需写差异项。先读显式配置或本地文件，再从 environment/server.env 推导程序路径。
[[ -f "$config" && -r "$config" ]] || { echo "无法读取服务器配置 $config" >&2; exit 2; }
unset inherited_devices
if [[ -v CUDA_VISIBLE_DEVICES ]]; then inherited_devices=$CUDA_VISIBLE_DEVICES; fi
if [[ ! "$config" -ef "$env_dir/server.env" ]]; then
    set -a
    # shellcheck disable=SC1090
    source "$config"
    set +a
    # 单独调并发或卡号仍可使用原主机。给出另一套目录时默认按新主机处理。
    if [[ -n ${AMBERHOME:-} && -n ${FEP_CONDA_PREFIX:-} ]]; then
        export FEP_SERVER="${FEP_SERVER:-custom}"
    fi
fi
# shellcheck source=environment/server.env
source "$env_dir/server.env"
if [[ -v inherited_devices ]]; then
    export CUDA_VISIBLE_DEVICES=$inherited_devices
elif [[ -v CUDA_VISIBLE_DEVICES ]]; then
    inherited_devices=$CUDA_VISIBLE_DEVICES
fi
mode=preview
if [[ $1 == doctor || $1 == setup ]]; then
    mode=$1
    shift
else
    [[ $1 != */* && $1 != . && $1 != .. && -f "$root/$1/design_manifest.csv" ]] || {
        echo "未找到框架 $1 的设计清单。用 ./run_fep.sh --list-frameworks 查看可选目录。" >&2
        exit 2
    }
    framework="$root/$1"
    entries=(0_initial_CIF/prepare_sources.py 1_ecto_CIF/prepare_ecto.py
             2_pdb/cif_to_pdb.py 3_leap_pdb/prepare_leap_pdb.py 4_build/run_leap_build.py
             5_constrained_minimization/minimize.py 6_min_check/check_min.py 7_heating/heat.py
             8_npt_equilibration/equilibrate.py 9_endpoint_check/check_endpoint.py
             10_hybrid_topology/build_hybrid.py 11_window_eq_prod/prepare_windows.py)
    [[ ${2:-} =~ ^([0-9]|10|11)$ ]] || { usage; exit 2; }
    stage=$2
    entry="$framework/${entries[$stage]}"
    for required in "$framework/local_runtime.py" "$entry"; do
        [[ -f "$required" ]] || { echo "框架 $1 缺少文件 $required" >&2; exit 2; }
    done
    shift 2
    for arg in "$@"; do
        if [[ $arg == --status || $arg == --check-review || $arg == --check-inputs ]]; then mode=inspect; fi
        if [[ $arg == --prepare ]]; then mode=prepare; fi
        if [[ $arg == --run || $arg == --export || $arg == --check-only || $arg == --select-only ]]; then mode=execute; fi
        if [[ $arg == --suggest && $stage == 3 ]]; then mode=suggest; fi
        if [[ ( $stage == 8 || $stage == 9 ) && $arg == --suggest ]]; then mode=inspect; fi
        if [[ ( $stage == 2 || $stage == 10 ) && ( $arg == --suggest || $arg == --check-review ) ]]; then mode=execute; fi
        if [[ $stage == 10 && ( $arg == --suggest-sidechains || $arg == --check-sidechains || $arg == --suggest-solvent-ions || $arg == --check-solvent-ions ) ]]; then mode=execute; fi
        if [[ $stage == 11 && $arg == --validate ]]; then mode=execute; fi
    done
fi

configured_home=$AMBERHOME
if [[ $mode == execute && $stage == 5 && ${PMEMD_MIN##*/} == pmemd.cuda*.MPI ]]; then
    echo "最小化不支持 CUDA MPI，请将 PMEMD_MIN 指向单卡程序。" >&2
    exit 2
fi
if [[ -n $FEP_CONDA_SH && $mode != preview ]]; then
    # Pro 6000 的 amber26 激活钩子会设置全部 Amber 变量，不能再手动 source amber.sh。
    if [[ -f $FEP_CONDA_SH && -r $FEP_CONDA_SH ]]; then
        # 不能让配置里的 AMBERHOME 掩盖激活钩子失效。按实际激活结果核对路径。
        unset AMBERHOME
        # shellcheck disable=SC1090
        source "$FEP_CONDA_SH"
        if ! conda activate "$FEP_CONDA_TARGET"; then
            echo "无法激活 $FEP_CONDA_TARGET，请核对 $FEP_CONDA_SH 与目标环境。" >&2
            exit 2
        fi
        if [[ -z ${CONDA_PREFIX:-} || ! $CONDA_PREFIX -ef $FEP_CONDA_PREFIX ]]; then
            echo "实际激活的环境 ${CONDA_PREFIX:-未激活} 与配置的 $FEP_CONDA_PREFIX 不一致" >&2
            exit 2
        fi
    elif [[ $mode != doctor && $mode != inspect ]]; then
        echo "无法读取 $FEP_CONDA_SH，换机请先执行 ./run_fep.sh setup --help" >&2
        exit 2
    fi
elif [[ $mode == setup || $mode == doctor || $mode == suggest || ( $mode == execute && ( ( $stage -ge 4 && $stage -le 8 ) || $stage == 10 || $stage == 11 ) ) ]]; then
    # 其他服务器可以用没有自动加载钩子的 Amber 安装。
    if [[ -n $AMBER_ENV && -f $AMBER_ENV && -r $AMBER_ENV ]]; then
        # shellcheck disable=SC1090
        source "$AMBER_ENV"
    elif [[ -n $AMBER_ENV && $mode == execute && $stage != 10 ]]; then
        echo "找不到 $AMBER_ENV，请检查 $config 或显式设置 AMBER_ENV 为空。" >&2
        exit 2
    fi
    export PATH="$FEP_AMBER_BIN:$FEP_CONDA_PREFIX/bin:$PATH"
    export LD_LIBRARY_PATH="$FEP_AMBER_LIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
if [[ -z ${AMBERHOME:-} || ( $AMBERHOME != "$configured_home" && ! $AMBERHOME -ef $configured_home ) ]]; then
    echo "激活后的 AMBERHOME ${AMBERHOME:-未设置} 与配置的 $configured_home 不一致，请检查激活钩子。" >&2
    exit 2
fi
if [[ -v inherited_devices ]]; then export CUDA_VISIBLE_DEVICES=$inherited_devices; fi
export OMP_NUM_THREADS=$FEP_OMP_THREADS OPENBLAS_NUM_THREADS=$FEP_OMP_THREADS MKL_NUM_THREADS=$FEP_OMP_THREADS
if [[ -n $FEP_USER_TOOLS && -d "$FEP_USER_TOOLS/gemmi" ]]; then
    export PYTHONPATH="$FEP_USER_TOOLS/gemmi${PYTHONPATH:+:$PYTHONPATH}"
fi
if [[ ( $mode == setup || $mode == doctor || $mode == suggest ) && -n $FEP_USER_TOOLS && $PROPKA == "$FEP_USER_TOOLS/propka/bin/propka3" ]]; then
    export PYTHONPATH="$FEP_USER_TOOLS/propka${PYTHONPATH:+:$PYTHONPATH}"
fi
set -u
python_cmd=$FEP_PYTHON
if ! command -v -- "$python_cmd" >/dev/null || [[ $python_cmd == */* && ! -x $python_cmd ]]; then
    if [[ $mode == preview || $mode == inspect || $mode == doctor ]]; then
        echo "未找到 $FEP_PYTHON，仅用系统 python3 做预览或诊断。" >&2
        python_cmd=python3
    else
        echo "找不到 $FEP_PYTHON。请检查 $config 或设置 FEP_PYTHON。" >&2
        exit 2
    fi
fi
if [[ $mode == doctor ]]; then
    exec "$python_cmd" -B "$prepare" doctor --config "$config" "$@"
fi
if [[ $mode == setup ]]; then
    exec "$python_cmd" -B "$prepare" setup "$@"
fi
exec "$python_cmd" -B "$entry" "$@"
