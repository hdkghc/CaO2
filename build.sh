#!/usr/bin/env bash
# CaO2 交互式构建脚本
#
# 用法：
#   ./build.sh                     交互菜单（默认）
#   ./build.sh build               配置（如需要）+ 构建
#   ./build.sh test [轮数]          连续跑 N 轮 ctest（默认 5）
#   ./build.sh all                 构建 + 5 轮测试
#   ./build.sh fresh               全新目录配置 + 构建 + 5 轮测试
#   ./build.sh clean               删除构建目录
#   ./build.sh cli                运行电路交互 CLI
#   ./build.sh gui                运行 GTK 模拟器
#   ./build.sh selftest           运行 GTK 无头自检
#   ./build.sh --help             显示帮助
#
# 环境变量：CAO2_BUILD_DIR（默认 build）、CAO2_BUILD_TYPE（默认 Release）、
#           CAO2_JOBS（默认 nproc）、CAO2_GTK=ON|OFF、CAO2_LTO=ON|OFF
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT" || exit 1

BUILD_DIR="${CAO2_BUILD_DIR:-build}"
BUILD_TYPE="${CAO2_BUILD_TYPE:-Release}"
GTK="${CAO2_GTK:-ON}"
LTO="${CAO2_LTO:-OFF}"
JOBS="${CAO2_JOBS:-$( (nproc 2>/dev/null || echo 2) )}"
ROUNDS="${CAO2_ROUNDS:-5}"

# 颜色（非终端自动关闭）
if [ -t 1 ]; then
    C_OK=$'\033[32m'; C_ERR=$'\033[31m'; C_DIM=$'\033[2m'; C_B=$'\033[1m'; C_Z=$'\033[0m'
else
    C_OK=''; C_ERR=''; C_DIM=''; C_B=''; C_Z=''
fi

say()  { printf '%s\n' "$*"; }
hdr()  { printf '\n%s== %s ==%s\n' "$C_B" "$*" "$C_Z"; }
ok()   { printf '%s✓ %s%s\n' "$C_OK" "$*" "$C_Z"; }
err()  { printf '%s✗ %s%s\n' "$C_ERR" "$*" "$C_Z" >&2; }
ask()  { # ask <提示> <默认值> → REPLY
    local prompt="$1" def="$2"
    if [ ! -t 0 ]; then REPLY="$def"; return; fi
    read -r -p "$prompt [$def]: " REPLY || REPLY="$def"
    REPLY="${REPLY:-$def}"
}

# GTK 依赖检查：缺少 gtk+-3.0 时自动关闭并提示
check_gtk() {
    if [ "$GTK" = ON ] && ! pkg-config --exists gtk+-3.0 2>/dev/null; then
        say "${C_DIM}未找到 gtk+-3.0，本次自动关闭 GTK 模拟器${C_Z}"
        GTK=OFF
    fi
}

need_cmake() {
    command -v cmake >/dev/null 2>&1 || { err "未找到 cmake"; exit 1; }
}

# 配置：首次或选项变化时重新运行 cmake -S . -B
configure() {
    need_cmake
    check_gtk
    local force="${1:-}"
    local cache="$BUILD_DIR/CMakeCache.txt"
    if [ -f "$cache" ] && [ "$force" != "force" ]; then
        # 已配置且关键选项一致则跳过
        local cur_type cur_gtk cur_lto
        cur_type="$(grep -E '^CMAKE_BUILD_TYPE:' "$cache" | head -1 | cut -d= -f2)"
        cur_gtk="$(grep -E '^CAO2_BUILD_GTK_SIM:' "$cache" | head -1 | cut -d= -f2)"
        cur_lto="$(grep -E '^CAO2_ENABLE_LTO:' "$cache" | head -1 | cut -d= -f2)"
        [ "$cur_gtk" = "ON" ] && cur_gtk=ON || cur_gtk=OFF
        [ "$cur_lto" = "ON" ] && cur_lto=ON || cur_lto=OFF
        if [ "$cur_type" = "$BUILD_TYPE" ] && [ "$cur_gtk" = "$GTK" ] && [ "$cur_lto" = "$LTO" ]; then
            say "${C_DIM}配置未变化，沿用 $BUILD_DIR${C_Z}"
            return 0
        fi
    fi
    hdr "配置 $BUILD_DIR（$BUILD_TYPE, GTK=$GTK, LTO=$LTO）"
    cmake -S . -B "$BUILD_DIR" \
        -DCMAKE_BUILD_TYPE="$BUILD_TYPE" \
        -DCAO2_BUILD_GTK_SIM="$GTK" \
        -DCAO2_ENABLE_LTO="$LTO" || { err "配置失败"; return 1; }
    ok "配置完成"
}

build() {
    configure || return 1
    hdr "构建 $BUILD_DIR（-j$JOBS）"
    cmake --build "$BUILD_DIR" -j"$JOBS" || { err "构建失败"; return 1; }
    ok "构建完成"
}

# 连续 N 轮 ctest；任何一轮失败立即停止并给出失败用例
run_tests() {
    local rounds="${1:-$ROUNDS}"
    [ -d "$BUILD_DIR" ] || { err "构建目录 $BUILD_DIR 不存在，请先构建"; return 1; }
    hdr "测试 $BUILD_DIR（$rounds 轮）"
    local i out rc
    for ((i = 1; i <= rounds; i++)); do
        out="$(ctest --test-dir "$BUILD_DIR" --output-on-failure 2>&1)"
        rc=$?
        if [ $rc -ne 0 ]; then
            printf '%s轮 %d/%d 失败：%s\n' "$C_ERR" "$i" "$rounds" "$C_Z"
            printf '%s\n' "$out" | tail -40
            return 1
        fi
        printf '  %s轮 %d/%d:%s %s\n' "$C_DIM" "$i" "$rounds" "$C_Z" \
            "$(printf '%s\n' "$out" | grep -E 'tests passed' | tail -1)"
    done
    ok "$rounds 轮测试全部通过"
}

# 全新目录构建并测试（目录需在可执行位置，/tmp 常见 noexec）
fresh() {
    local dir="${BUILD_FRESH_DIR:-$ROOT/../cao2-fresh-build}"
    hdr "全新构建 $dir"
    rm -rf "$dir"
    cmake -S . -B "$dir" \
        -DCMAKE_BUILD_TYPE="$BUILD_TYPE" \
        -DCAO2_BUILD_GTK_SIM="$GTK" \
        -DCAO2_ENABLE_LTO="$LTO" || { err "配置失败"; return 1; }
    cmake --build "$dir" -j"$JOBS" || { err "构建失败"; return 1; }
    local saved="$BUILD_DIR"
    BUILD_DIR="$dir"
    run_tests "$ROUNDS"
    local rc=$?
    BUILD_DIR="$saved"
    return $rc
}

do_clean() {
    hdr "清理 $BUILD_DIR"
    ask "确认删除 $BUILD_DIR ? (y/N)" "N"
    case "$REPLY" in y|Y|yes) rm -rf "$BUILD_DIR"; ok "已删除 $BUILD_DIR" ;; *) say "取消" ;; esac
}

run_cli() {
    local exe="$BUILD_DIR/RT1011/circuit/cao2-circuit-cli"
    [ -x "$exe" ] || { err "未找到 $exe，请先构建"; return 1; }
    exec "$exe"
}

run_gui() {
    local exe="$BUILD_DIR/frontends/gtk-simulator/cao2-gtk-sim"
    [ -x "$exe" ] || { err "未找到 $exe（需 GTK=ON 并构建）"; return 1; }
    if [ -z "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ]; then
        err "没有图形环境（DISPLAY/WAYLAND_DISPLAY 为空），可改用 selftest"
        return 1
    fi
    exec "$exe"
}

run_selftest() {
    local exe="$BUILD_DIR/frontends/gtk-simulator/cao2-gtk-sim"
    [ -x "$exe" ] || { err "未找到 $exe（需 GTK=ON 并构建）"; return 1; }
    "$exe" --selftest
}

status_line() {
    printf '%s当前配置：目录=%s 类型=%s GTK=%s LTO=%s 并行=%s 测试轮数=%s%s\n' \
        "$C_DIM" "$BUILD_DIR" "$BUILD_TYPE" "$GTK" "$LTO" "$JOBS" "$ROUNDS" "$C_Z"
}

menu() {
    while true; do
        say ""
        say "${C_B}CaO2 构建菜单${C_Z}"
        status_line
        say "  1) 配置（执行 cmake）"
        say "  2) 构建"
        say "  3) 运行测试（连续 $ROUNDS 轮）"
        say "  4) 构建 + 测试"
        say "  5) 全新目录构建 + 测试"
        say "  6) 清理构建目录"
        say "  7) 切换构建类型（当前 $BUILD_TYPE）"
        say "  8) 切换 GTK 模拟器（当前 $GTK）"
        say "  9) 切换 LTO（当前 $LTO）"
        say " 10) 设置并行度（当前 $JOBS）"
        say " 11) 设置测试轮数（当前 $ROUNDS）"
        say " 12) 运行电路交互 CLI"
        say " 13) 运行 GTK 模拟器"
        say " 14) GTK 无头自检（--selftest）"
        say "  0) 退出"
        if [ ! -t 0 ]; then
            # 非交互：读不到输入即退出
            read -r choice || { say ""; return 0; }
        else
            read -r -p "选择> " choice || return 0
        fi
        case "${choice:-}" in
            1) configure force ;;
            2) build ;;
            3) run_tests "$ROUNDS" ;;
            4) build && run_tests "$ROUNDS" ;;
            5) fresh ;;
            6) do_clean ;;
            7) ask "构建类型 (Release/Debug/RelWithDebInfo/MinSizeRel)" "$BUILD_TYPE"; BUILD_TYPE="$REPLY" ;;
            8) if [ "$GTK" = ON ]; then GTK=OFF; else GTK=ON; fi; say "GTK=$GTK" ;;
            9) if [ "$LTO" = ON ]; then LTO=OFF; else LTO=ON; fi; say "LTO=$LTO" ;;
            10) ask "并行度" "$JOBS"; JOBS="${REPLY:-$JOBS}" ;;
            11) ask "测试轮数" "$ROUNDS"; ROUNDS="${REPLY:-$ROUNDS}" ;;
            12) run_cli ;;
            13) run_gui ;;
            14) run_selftest ;;
            0|q|Q|exit|quit) return 0 ;;
            '') ;;
            *) say "无效选择：$choice" ;;
        esac
    done
}

usage() {
    sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'
}

case "${1:-menu}" in
    menu)     menu ;;
    configure) configure force ;;
    build)    build ;;
    test)     run_tests "${2:-$ROUNDS}" ;;
    all)      build && run_tests "$ROUNDS" ;;
    fresh)    fresh ;;
    clean)    rm -rf "$BUILD_DIR"; ok "已删除 $BUILD_DIR" ;;
    cli)      run_cli ;;
    gui)      run_gui ;;
    selftest) run_selftest ;;
    -h|--help|help) usage ;;
    *) err "未知命令：$1"; usage; exit 2 ;;
esac
