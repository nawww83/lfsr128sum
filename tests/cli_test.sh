#!/usr/bin/env bash
# CLI-регрессия для lfsr128sum.
# Запуск: tests/cli_test.sh <путь к бинарнику lfsr128sum>
# Проверяет коды возврата и поведение, которые не покрываются самотестом:
#   * --check и порядок опций (ключ перед -c не должен превращать проверку в хэширование);
#   * коды возврата при пустом/мусорном списке сумм и при частичном отказе;
#   * round-trip путей (файл из подкаталога должен находиться при проверке);
#   * "--" и имена файлов, начинающиеся с '-';
#   * защиту от самозатирания через -o.

set -uo pipefail

BIN=${1:?использование: cli_test.sh <путь к lfsr128sum>}
if [[ ! -x $BIN ]]; then
    echo "бинарник не найден или не исполняемый: $BIN" >&2
    exit 2
fi
# Скрипт работает во временном каталоге, поэтому путь к бинарнику делаем абсолютным.
BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")

WORK=$(mktemp -d "${TMPDIR:-/tmp}/lfsr128sum_cli.XXXXXX") || exit 2
trap 'rm -rf "$WORK"' EXIT
cd "$WORK" || exit 2

total=0
failed=0
LOG=$WORK/out.log

ok()  { total=$((total + 1)); echo "[ OK ] $1"; }
bad() { total=$((total + 1)); failed=$((failed + 1)); echo "[FAIL] $1"; }

show_log() {
    sed 's/^/       /' "$LOG" 2>/dev/null | head -6
}

# expect_status <zero|nonzero> <имя> <команда...>
expect_status() {
    local want=$1 name=$2
    shift 2
    "$@" >"$LOG" 2>&1
    local rc=$?
    if [[ $want == zero && $rc -eq 0 ]] || [[ $want == nonzero && $rc -ne 0 ]]; then
        ok "$name"
    else
        bad "$name (код возврата $rc, ожидался $want)"
        show_log
    fi
}

# expect_output <regex> <имя> <команда...>
expect_output() {
    local pattern=$1 name=$2
    shift 2
    "$@" >"$LOG" 2>&1
    if grep -qE -- "$pattern" "$LOG"; then
        ok "$name"
    else
        bad "$name"
        show_log
    fi
}

printf 'hello\n' >a.bin
printf 'nested\n' >sub_placeholder
mkdir -p sub
mv sub_placeholder sub/b.bin
printf 'secret' >key.bin
printf 'dash\n' >./-dash.bin

# --- Сервисные режимы и разбор аргументов -----------------------------------
expect_status zero "самотест проходит" "$BIN" --test
expect_status zero "без аргументов печатается справка" "$BIN"
expect_status zero "--help" "$BIN" --help
expect_status nonzero "неизвестная опция отвергается" "$BIN" --nope a.bin
expect_status nonzero "-o без значения" "$BIN" a.bin -o
expect_status nonzero "пустое значение --output= отвергается" "$BIN" a.bin --output=
expect_status nonzero "пустое значение --key-file= отвергается" "$BIN" a.bin --key-file=
expect_status nonzero "ключ указан дважды" "$BIN" a.bin --key ab --key-file key.bin
expect_status nonzero "--check без списка" "$BIN" -c
expect_status nonzero "--check не принимает -o" "$BIN" -c sums_missing.lfsr -o out.txt
expect_status nonzero "режим --test не принимает файлы" "$BIN" --test a.bin

# --- Расчёт и проверка ------------------------------------------------------
expect_status zero "расчёт хэша файла" "$BIN" a.bin
expect_output '^\$lfsr128\$v5\$[0-9a-f]{32}  a\.bin$' "формат строки суммы" "$BIN" a.bin

expect_status zero "создание списка сумм" "$BIN" a.bin -o sums.lfsr
expect_status zero "проверка списка" "$BIN" --check sums.lfsr
expect_output 'ЦЕЛОСТЕН' "статус ЦЕЛОСТЕН" "$BIN" --check sums.lfsr

expect_status nonzero "порядок: --key-file перед -c (ключ не тот)" "$BIN" --key-file key.bin -c sums.lfsr
expect_output 'Итоги проверки' "порядок: проверка всё-таки выполнена" "$BIN" --key-file key.bin -c sums.lfsr

# --- MAC --------------------------------------------------------------------
expect_status zero "MAC: создание суммы" "$BIN" a.bin --key-file key.bin -o sums.mac
expect_status zero "MAC: проверка тем же ключом" "$BIN" -c sums.mac --key-file key.bin
expect_status zero "MAC: проверка через --key=hex" "$BIN" -c sums.mac --key=736563726574
expect_status nonzero "MAC: проверка без ключа не сходится" "$BIN" -c sums.mac

# --- Пути -------------------------------------------------------------------
expect_status zero "хэш файла из подкаталога" "$BIN" sub/b.bin -o sub.lfsr
expect_output 'sub/b\.bin' "путь из подкаталога сохранён" cat sub.lfsr
expect_status zero "проверка файла из подкаталога" "$BIN" -c sub.lfsr

printf 'tail-space\n' >'trail '
expect_status zero "хэш имени с пробелом на конце" "$BIN" 'trail ' -o trail.lfsr
expect_status zero "проверка имени с пробелом на конце" "$BIN" -c trail.lfsr

# Имя с ведущим пробелом: в файле сумм получается три пробела подряд,
# проверка обязана отступить ровно два (разделитель) и сохранить третий.
printf 'lead-space\n' >' lead.bin'
expect_status zero "хэш имени с пробелом в начале" "$BIN" ' lead.bin' -o lead.lfsr
expect_status zero "проверка имени с пробелом в начале" "$BIN" -c lead.lfsr
expect_output 'ЦЕЛОСТЕН' "имя с ведущим пробелом найдено" "$BIN" -c lead.lfsr

# Имена с \, переводом строки и CR экранируются (формат в духе sha256sum).
printf 'newline\n' >$'line\nbreak.txt'
expect_status zero "хэш имени с переводом строки" "$BIN" $'line\nbreak.txt' -o newline.lfsr
expect_output '^\\\$lfsr128\$v5\$[0-9a-f]{32}  line\\nbreak\.txt$' \
    "имя с переводом строки экранировано" cat newline.lfsr
expect_status zero "проверка имени с переводом строки" "$BIN" -c newline.lfsr
expect_output 'Всего успешно проверено файлов:.*1' \
    "имя с переводом строки найдено" "$BIN" -c newline.lfsr

printf 'carriage\n' >$'cr\r'
expect_status zero "хэш имени с завершающим CR" "$BIN" $'cr\r' -o cr.lfsr
expect_status zero "проверка имени с завершающим CR" "$BIN" -c cr.lfsr
expect_output 'Всего успешно проверено файлов:.*1' \
    "имя с завершающим CR найдено" "$BIN" -c cr.lfsr

printf 'backslash\n' >$'back\\slash.txt'
expect_status zero "хэш имени с обратной косой чертой" "$BIN" $'back\\slash.txt' -o backslash.lfsr
expect_output '^\\\$lfsr128\$v5\$[0-9a-f]{32}  back\\\\slash\.txt$' \
    "обратная косая черта экранирована" cat backslash.lfsr
expect_status zero "проверка имени с обратной косой чертой" "$BIN" -c backslash.lfsr
expect_output 'Всего успешно проверено файлов:.*1' \
    "имя с обратной косой чертой найдено" "$BIN" -c backslash.lfsr

printf '\\$lfsr128$v5$00112233445566778899aabbccddeeff  bad\\qname\n' >bad_escape.lfsr
expect_status nonzero "некорректное экранирование имени отвергается" "$BIN" -c bad_escape.lfsr

# Одиночный пробел-разделитель (старый формат) по-прежнему допустим.
HASH_LINE=$("$BIN" a.bin | awk '{print $1}')
printf '%s a.bin\n' "$HASH_LINE" >legacy_space.lfsr
expect_status zero "одиночный пробел-разделитель" "$BIN" -c legacy_space.lfsr

# Несколько пробелов-разделителей тоже допустимы (fallback-разбор).
printf '%s    a.bin\n' "$HASH_LINE" >four_spaces.lfsr
expect_status zero "четыре пробела-разделителя" "$BIN" -c four_spaces.lfsr

# --- Мусорные списки --------------------------------------------------------
printf '   \n\t\n' >blank.lfsr
expect_status nonzero "пустой список сумм" "$BIN" -c blank.lfsr

printf '$lfsr128$v5$00112233445566778899aabbccddeefz  a.bin\n' >bad.lfsr
expect_status nonzero "мусорный hex отвергается" "$BIN" -c bad.lfsr
expect_output 'ФОРМАТА HEX' "мусорный hex: внятная диагностика" "$BIN" -c bad.lfsr

printf '00112233445566778899aabbccddeeff  a.bin\n' >legacy.lfsr
expect_status nonzero "строка без префикса версии" "$BIN" -c legacy.lfsr

printf '$lfsr128$v9$00112233445566778899aabbccddeeff  no_such_file.bin\n' >unknown_ver.lfsr
expect_output 'НЕПОДДЕРЖИВАЕМАЯ ВЕРСИЯ' "неизвестная версия сообщается до поиска файла" "$BIN" -c unknown_ver.lfsr

# При несовпадении файл не должен считаться «успешно проверенным».
printf 'changed\n' >a2.bin
"$BIN" a2.bin -o a2.lfsr >/dev/null 2>&1
printf 'other\n' >a2.bin
expect_output 'Всего успешно проверено файлов:.*0' "несовпадение не считается успешной проверкой" "$BIN" -c a2.lfsr

# --- Частичный отказ и самозатирание ---------------------------------------
expect_status nonzero "недоступный вход в пачке" "$BIN" a.bin no_such.bin
expect_output 'a\.bin' "доступный файл всё же обработан" "$BIN" a.bin no_such.bin
expect_status nonzero "-o совпадает с входным файлом" "$BIN" a.bin -o a.bin

# --- "--" -------------------------------------------------------------------
expect_status zero "-- перед именем с дефисом" "$BIN" -o dash.lfsr -- -dash.bin
expect_status zero "проверка списка с именем через дефис" "$BIN" -c dash.lfsr

echo
if (( failed == 0 )); then
    echo "CLI tests: $total/$total passed"
    exit 0
fi
echo "CLI tests: $((total - failed))/$total passed, FAILED: $failed"
exit 1
