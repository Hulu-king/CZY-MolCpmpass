#!/usr/bin/env bash
set -Eeuo pipefail

# 安全版 Python 工具安装脚本
# 目标：
# 1) Open Babel 只走 Ubuntu/Debian 系统包
# 2) 禁止 pip / requirements.txt 再去安装或升级 openbabel
# 3) 虚拟环境使用 --system-site-packages，让 python3-openbabel 在 venv 内可见
# 4) 即使当前 shell 正处于旧 .venv 中，重建 venv 时也强制使用系统 python

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="${VENV_DIR:-$SCRIPT_DIR/.venv}"
REQUIREMENTS_FILE="${REQUIREMENTS_FILE:-$SCRIPT_DIR/requirements.txt}"

# 优先锁定系统 Python，避免当前激活的 .venv 被删后 python3 路径失效
detect_system_python() {
  if [[ -n "${PYTHON_BIN:-}" && -x "${PYTHON_BIN:-}" ]]; then
    printf '%s\n' "$PYTHON_BIN"
    return
  fi

  for candidate in /usr/bin/python3 python3; do
    if command -v "$candidate" >/dev/null 2>&1; then
      local resolved
      resolved="$(command -v "$candidate")"
      printf '%s\n' "$resolved"
      return
    fi
  done

  printf '%s\n' "python3"
}

PYTHON_BIN="$(detect_system_python)"

PIP_PACKAGES=(
  numpy
  scipy
  pandas
  matplotlib
  seaborn
  biopython
  tqdm
  requests
  PySide6
  PySide6
)

APT_PACKAGES=(
  python3
  python3-venv
  python3-pip
  python3-dev
  build-essential
  pkg-config
  swig
  openbabel
  libopenbabel-dev
  python3-openbabel
)

BLOCKED_PYPI_REGEX='^[[:space:]]*(openbabel|openbabel-wheel|pybel)([[:space:]]*([<>=!~]=?|===).*)?$'

log() {
  printf '\n[%s] %s\n' "$(date '+%H:%M:%S')" "$*"
}

warn() {
  printf '\n[WARN] %s\n' "$*" >&2
}

die() {
  printf '\n[ERROR] %s\n' "$*" >&2
  exit 1
}

need_cmd() {
  command -v "$1" >/dev/null 2>&1 || die "缺少命令: $1"
}

pkg_installed() {
  dpkg-query -W -f='${Status}\n' "$1" 2>/dev/null | grep -q 'install ok installed'
}

install_missing_apt_packages() {
  local missing=()
  local pkg

  for pkg in "${APT_PACKAGES[@]}"; do
    if ! pkg_installed "$pkg"; then
      missing+=("$pkg")
    fi
  done

  if ((${#missing[@]} == 0)); then
    log "APT 依赖都已存在，不执行任何 openbabel 升级动作。"
    return
  fi

  log "仅安装缺失的系统依赖: ${missing[*]}"
  sudo apt update
  sudo apt install -y "${missing[@]}"
}

check_system_openbabel() {
  need_cmd "$PYTHON_BIN"
  need_cmd obabel

  log "检查系统层 Open Babel"
  log "当前用于建环境的 Python: $PYTHON_BIN"
  obabel -V || die "obabel 无法正常运行"

  "$PYTHON_BIN" - <<'PY'
import sys

checks = [
    "from openbabel import openbabel",
    "import openbabel",
    "from openbabel import pybel",
]

for code in checks:
    try:
        ns = {}
        exec(code, ns, ns)
        print(f"System Python OK: {code}")
        break
    except Exception as e:
        print(f"System Python FAIL: {code} -> {e}")
else:
    sys.exit(1)
PY
}

recreate_venv_if_requested() {
  if [[ -d "$VENV_DIR" && "${RECREATE_VENV:-0}" == "1" ]]; then
    log "RECREATE_VENV=1，删除旧虚拟环境: $VENV_DIR"
    rm -rf "$VENV_DIR"
    hash -r 2>/dev/null || true
  fi
}

ensure_venv() {
  recreate_venv_if_requested

  if [[ -f "$VENV_DIR/pyvenv.cfg" ]]; then
    if ! grep -qi '^include-system-site-packages *= *true' "$VENV_DIR/pyvenv.cfg"; then
      die "现有虚拟环境未开启 system-site-packages。
解决方法：
  deactivate
  hash -r
  PYTHON_BIN=/usr/bin/python3 RECREATE_VENV=1 ./$(basename "$0")"
    fi
    log "复用已有虚拟环境: $VENV_DIR"
  else
    log "创建虚拟环境（启用 --system-site-packages）"
    "$PYTHON_BIN" -m venv --system-site-packages "$VENV_DIR"
  fi

  [[ -x "$VENV_DIR/bin/python" ]] || die "虚拟环境创建失败：$VENV_DIR/bin/python 不存在"

  # shellcheck disable=SC1090
  source "$VENV_DIR/bin/activate"

  python -m pip install --upgrade pip
}

install_requirements_safely() {
  if [[ ! -f "$REQUIREMENTS_FILE" ]]; then
    log "未发现 requirements.txt，跳过 requirements 安装。"
    return
  fi

  local filtered
  filtered="$(mktemp)"

  awk '
    {
      line=$0
      raw=line
      gsub(/\r/, "", line)

      lower=tolower(line)

      if (line ~ /^[[:space:]]*#/ || line ~ /^[[:space:]]*$/) {
        print raw
      } else if (lower ~ /^[[:space:]]*(openbabel|openbabel-wheel|pybel)([[:space:]]*([<>=!~]=?|===).*)?$/) {
        print "# blocked by installer: " raw
      } else {
        print raw
      }
    }
  ' "$REQUIREMENTS_FILE" > "$filtered"

  if grep -Eqi "$BLOCKED_PYPI_REGEX" "$REQUIREMENTS_FILE"; then
    warn "已从 requirements.txt 中自动屏蔽 openbabel/openbabel-wheel/pybel。"
  fi

  log "从过滤后的 requirements.txt 安装依赖"
  python -m pip install -r "$filtered"
  rm -f "$filtered"
}

install_pip_packages_safely() {
  local safe_packages=()
  local pkg

  for pkg in "${PIP_PACKAGES[@]}"; do
    case "$pkg" in
      openbabel|openbabel-wheel|pybel)
        warn "已跳过受保护的包: $pkg"
        ;;
      *)
        safe_packages+=("$pkg")
        ;;
    esac
  done

  if ((${#safe_packages[@]} == 0)); then
    log "没有需要额外安装的 pip 包。"
    return
  fi

  log "安装普通 Python 包: ${safe_packages[*]}"
  python -m pip install "${safe_packages[@]}"
}

check_openbabel_inside_venv() {
  log "检查虚拟环境里的 Open Babel 可见性"
  python - <<'PY'
import sys

checks = [
    "from openbabel import openbabel",
    "import openbabel",
    "from openbabel import pybel",
]

for code in checks:
    try:
        ns = {}
        exec(code, ns, ns)
        print(f"OK: {code}")
        break
    except Exception as e:
        print(f"FAIL: {code} -> {e}")
else:
    sys.exit(1)
PY
}

print_summary() {
  cat <<TXT

完成。

已做的关键保护：
1. 只在 APT 层处理 openbabel / libopenbabel-dev / python3-openbabel
2. 虚拟环境强制使用 --system-site-packages
3. 自动过滤 requirements.txt 里的 openbabel / openbabel-wheel / pybel
4. 不会再执行 pip install -U openbabel 之类的危险操作
5. 重建 .venv 时强制走系统 Python，避免“删掉当前激活 venv 后 python3 失效”

常用运行方式：
  chmod +x "./install_python_tools.sh"
  "./install_python_tools.sh"

强制重建虚拟环境：
  deactivate
  hash -r
  PYTHON_BIN=/usr/bin/python3 RECREATE_VENV=1 "./install_python_tools.sh"

虚拟环境位置：
  $VENV_DIR
TXT
}

main() {
  install_missing_apt_packages
  check_system_openbabel
  ensure_venv
  install_requirements_safely
  install_pip_packages_safely
  check_openbabel_inside_venv
  print_summary
}

main "$@"
