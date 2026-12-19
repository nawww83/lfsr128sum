#include "progress_bar.h"
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <optional>
#include <sstream>
#include <fstream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#include <fcntl.h>
#include <io.h>
#else
#include <unistd.h>
#endif

#include "version.h"

#include "lfsr_file_hash.h"
#include "lfsr_test_suite.h"

// Проверяем все возможные макросы компиляторов
#if !defined(USE_SSE)
#define SIMD_STATUS "скалярный C++ fallback"
#elif defined(__AVX2__)
#define SIMD_STATUS "AVX2"
#elif defined(__AVX__)
#define SIMD_STATUS "AVX"
#elif defined(__SSE4_2__)
#define SIMD_STATUS "SSE4.2"
#elif defined(__SSE4_1__)
#define SIMD_STATUS "SSE4.1"
#elif defined(_M_AMD64) || defined(_M_X64) || defined(__x86_64__)
#define SIMD_STATUS "x86_64 (Base SSE2)"
#else
#define SIMD_STATUS "НЕ ОПРЕДЕЛЕН (Generic C++)"
#endif

#ifdef SIMD_ENABLED
#define CMAKE_FLAG "ОК"
#else
#define CMAKE_FLAG "скалярный путь"
#endif

[[maybe_unused]] void print_simd_info()
{
    std::cout << "--- Информация о сборке ---" << std::endl;
    std::cout << "Набор инструкций: " << SIMD_STATUS << std::endl;
    std::cout << "Флаг из CMake:    " << CMAKE_FLAG << std::endl;
    std::cout << "---------------------------" << std::endl;
}

namespace fs = std::filesystem;

// ========================================================================
// Keyed-режим (MAC): ключ задаётся hex-строкой или файлом с байтами.
// Ключ дополняется нулями до 64 байт, поэтому пароль сюда передавать нельзя —
// его надо сначала прогнать через KDF (argon2/scrypt) и взять 32 байта.
// ========================================================================

static bool hex_nibble(char c, uint8_t &out)
{
    if (c >= '0' && c <= '9') { out = static_cast<uint8_t>(c - '0'); return true; }
    if (c >= 'a' && c <= 'f') { out = static_cast<uint8_t>(c - 'a' + 10); return true; }
    if (c >= 'A' && c <= 'F') { out = static_cast<uint8_t>(c - 'A' + 10); return true; }
    return false;
}

static std::optional<std::vector<uint8_t>> parse_hex_key(std::string_view hex)
{
    if (hex.empty() || hex.size() % 2 != 0 || hex.size() > lfsr_hash::KEY_MAX * 2)
        return std::nullopt;

    std::vector<uint8_t> key(hex.size() / 2);
    for (size_t i = 0; i < key.size(); ++i)
    {
        uint8_t hi, lo;
        if (!hex_nibble(hex[2 * i], hi) || !hex_nibble(hex[2 * i + 1], lo))
            return std::nullopt;
        key[i] = static_cast<uint8_t>((hi << 4) | lo);
    }
    return key;
}

/// Читается ли ключ из stdin: путь "-" вместо имени файла.
static bool key_from_stdin(const fs::path &p)
{
    return p == fs::path("-");
}

/// Является ли stdin терминалом (тогда ключ из него не читаем).
static bool stdin_is_tty()
{
#ifdef _WIN32
    return _isatty(_fileno(stdin)) != 0;
#else
    return isatty(STDIN_FILENO) != 0;
#endif
}

/**
 * @brief Прочитать ключ из файла или из stdin (путь "-").
 * @details Один завершающий перевод строки (LF или CRLF) отбрасывается, чтобы
 * годился и файл, созданный редактором, и `echo secret | ... > key` без
 * флага -n. Ключ с настоящим последним байтом 0x0A передаётся двумя
 * переводами строки: лишний отбросится.
 * Читается не больше KEY_MAX + 2 байт, поэтому `--key-file /dev/zero`
 * не съест память.
 */
static std::optional<std::vector<uint8_t>> read_key_file(const fs::path &p)
{
    const std::size_t limit = lfsr_hash::KEY_MAX + 2;
    std::vector<uint8_t> key;
    key.reserve(limit);

    if (key_from_stdin(p))
    {
#ifdef _WIN32
        // Иначе CRT превратит \r\n в \n и обрежет байты не по-честному.
        _setmode(_fileno(stdin), _O_BINARY);
#endif
        char c;
        while (key.size() < limit && std::cin.get(c))
            key.push_back(static_cast<uint8_t>(c));
        if (std::cin.bad() || (std::cin.fail() && !std::cin.eof()))
            return std::nullopt;
    }
    else
    {
        std::ifstream in(p, std::ios::binary);
        if (!in.is_open())
            return std::nullopt;
        char c;
        while (key.size() < limit && in.get(c))
            key.push_back(static_cast<uint8_t>(c));
        if (in.bad() || (in.fail() && !in.eof()))
            return std::nullopt;
    }

    if (!key.empty() && key.back() == '\n')
    {
        key.pop_back();
        if (!key.empty() && key.back() == '\r')
            key.pop_back();
    }

    if (key.empty() || key.size() > lfsr_hash::KEY_MAX)
        return std::nullopt;
    return key;
}

// ========================================================================
// Разбор командной строки.
// Опции распознаются в любом порядке; после "--" идут только имена файлов.
// ========================================================================

namespace cli
{
    enum class mode
    {
        hash,    // расчёт контрольных сумм (по умолчанию)
        check,   // проверка по списку сумм
        test,    // самотест
        bench,   // бенчмарк
        version, // версия
        help     // справка
    };

    struct options
    {
        mode m_mode = mode::hash;
        bool mode_set = false;
        std::vector<fs::path> files;
        std::optional<fs::path> output;
        std::optional<std::string> key_hex;
        std::optional<fs::path> key_file;
    };

    inline bool set_mode(options &o, mode m, std::string_view flag)
    {
        if (o.mode_set && o.m_mode != m)
        {
            std::cerr << "Ошибка: опция " << flag << " несовместима с другим выбранным режимом.\n";
            return false;
        }
        o.m_mode = m;
        o.mode_set = true;
        return true;
    }

    /**
     * @brief Разобрать аргументы.
     * @return false, если опции заданы неверно (сообщение уже выведено).
     */
    inline bool parse(int argc, char *argv[], options &o)
    {
        bool end_of_options = false;

        for (int i = 1; i < argc; ++i)
        {
            std::string_view a = argv[i];

            // Имя файла: не начинается с '-' либо идёт после "--".
            if (end_of_options || a.empty() || a[0] != '-' || a == "-")
            {
                o.files.emplace_back(a);
                continue;
            }
            if (a == "--")
            {
                end_of_options = true;
                continue;
            }

            // Длинные опции допускают форму --name=value.
            std::string_view value;
            bool has_value = false;
            if (const auto eq = a.find('='); eq != std::string_view::npos)
            {
                value = a.substr(eq + 1);
                a = a.substr(0, eq);
                has_value = true;
            }

            auto take_value = [&](std::string_view flag) -> bool
            {
                if (!has_value)
                {
                    if (i + 1 >= argc)
                    {
                        std::cerr << "Ошибка: после " << flag << " не указано значение.\n";
                        return false;
                    }
                    value = argv[++i];
                }
                // Пустое значение (--output=, --key-file "" и т.п.) недопустимо:
                // иначе fs::path("") тихо превратится в текущий каталог.
                if (value.empty())
                {
                    std::cerr << "Ошибка: опция " << flag << " требует непустое значение.\n";
                    return false;
                }
                return true;
            };

            auto no_value = [&](std::string_view flag) -> bool
            {
                if (has_value)
                {
                    std::cerr << "Ошибка: опция " << flag << " не принимает значение.\n";
                    return false;
                }
                return true;
            };

            if (a == "-h" || a == "--help")
            {
                if (!no_value(a) || !set_mode(o, mode::help, a)) return false;
            }
            else if (a == "--version" || a == "-v")
            {
                if (!no_value(a) || !set_mode(o, mode::version, a)) return false;
            }
            else if (a == "--test")
            {
                if (!no_value(a) || !set_mode(o, mode::test, a)) return false;
            }
            else if (a == "--bench")
            {
                if (!no_value(a) || !set_mode(o, mode::bench, a)) return false;
            }
            else if (a == "-c" || a == "--check")
            {
                if (!no_value(a) || !set_mode(o, mode::check, a)) return false;
            }
            else if (a == "-o" || a == "--output")
            {
                if (!take_value(a)) return false;
                if (o.output)
                {
                    std::cerr << "Ошибка: " << a << " указан более одного раза.\n";
                    return false;
                }
                o.output = fs::path(value);
            }
            else if (a == "-k" || a == "--key")
            {
                if (!take_value(a)) return false;
                if (o.key_hex || o.key_file)
                {
                    std::cerr << "Ошибка: ключ указан более одного раза.\n";
                    return false;
                }
                o.key_hex = std::string(value);
            }
            else if (a == "--key-file")
            {
                if (!take_value(a)) return false;
                if (o.key_hex || o.key_file)
                {
                    std::cerr << "Ошибка: ключ указан более одного раза.\n";
                    return false;
                }
                o.key_file = fs::path(value);
            }
            else
            {
                std::cerr << "Ошибка: неизвестная опция \"" << a << "\".\n"
                             "Файлы, имя которых начинается с '-', передавайте после \"--\".\n";
                return false;
            }
        }

        // Сервисные режимы не принимают ни файлов, ни опций расчёта.
        switch (o.m_mode)
        {
        case mode::help:
        case mode::version:
        case mode::test:
        case mode::bench:
            if (!o.files.empty() || o.output || o.key_hex || o.key_file)
            {
                std::cerr << "Ошибка: выбранный режим не принимает файлов и опций расчёта.\n";
                return false;
            }
            break;
        case mode::hash:
            break;
        case mode::check:
            if (o.output)
            {
                std::cerr << "Ошибка: опция -o/--output несовместима с режимом --check.\n";
                return false;
            }
            break;
        }
        return true;
    }

    /// Построить ключевой контекст, если ключ задан.
    inline bool make_key_ctx(const options &o, std::optional<lfsr_hash::key_ctx> &out)
    {
        if (!o.key_hex && !o.key_file)
            return true;

        std::optional<std::vector<uint8_t>> raw;
        if (o.key_hex)
        {
            raw = parse_hex_key(*o.key_hex);
            if (!raw)
            {
                std::cerr << "Ошибка: --key должен быть hex-строкой из 2..128 символов "
                             "(1..64 байта).\n";
                return false;
            }
        }
        else
        {
            const fs::path &file = *o.key_file;
            if (key_from_stdin(file) && stdin_is_tty())
            {
                std::cerr << "Ошибка: --key-file - читает ключ из stdin, а stdin — терминал.\n"
                             "Перенаправьте ввод: lfsr128sum <файл> --key-file - < key.bin\n"
                             "Для ручного ввода используйте --key <hex>.\n";
                return false;
            }
            raw = read_key_file(file);
            if (!raw)
            {
                std::cerr << "Ошибка: не удалось прочитать ключ из \"" << file.string()
                          << "\" (нужно 1..64 байта).\n";
                return false;
            }
        }

        try
        {
            out = lfsr_hash::make_key(std::as_bytes(std::span(*raw)));
        }
        catch (const std::invalid_argument &e)
        {
            std::cerr << "Ошибка: " << e.what() << "\n";
            return false;
        }
        return true;
    }
} // namespace cli

static bool verify_checksum_file(const fs::path& checksum_file_path,
                                 const lfsr_hash::key_ctx* key = nullptr) {
    fs::path absolute_checksum_path = fs::absolute(checksum_file_path);

    std::ifstream infile(absolute_checksum_path, std::ios::binary); // Открываем как binary, чтобы точно видеть байты
    if (!infile.is_open()) {
        std::cerr << "Ошибка: Не удалось открыть файл контрольных сумм: "
                  << absolute_checksum_path.string() << "\n";
        return false;
    }

    std::string line;
    bool all_files_ok = true;
    size_t line_counter = 0;

    // Счетчики для итогового отчета
    size_t files_successful = 0;
    size_t files_failed = 0;

    // ANSI цвета для вывода
    const std::string_view RESET = "\033[0m";
    const std::string_view RED = "\033[31m";
    const std::string_view GREEN = "\033[32m";
    const std::string_view CYAN = "\033[36m";

    char bom[2];
    if (infile.read(bom, 2)) {
        unsigned char b0 = static_cast<unsigned char>(bom[0]);
        unsigned char b1 = static_cast<unsigned char>(bom[1]);

        // Проверяем оба варианта UTF-16 (LE и BE)
        if ((b0 == 0xFF && b1 == 0xFE) || (b0 == 0xFE && b1 == 0xFF)) {
            std::string variant = (b0 == 0xFF) ? "LE" : "BE";
            std::cerr << RED << "Ошибка: Файл хэшей сохранен в кодировке UTF-16 (" << variant << ").\n"
                      << "Пожалуйста, пересохраните файл в кодировке UTF-8 или ASCII." << RESET << "\n";
            return false;
        }
    }
    if (infile.bad()) {
        std::cerr << RED << "Ошибка чтения файла контрольных сумм: "
                  << absolute_checksum_path.string() << RESET << "\n";
        return false;
    }

    // Обязательно сбрасываем флаги (на случай EOF/FAIL при чтении 2 байт) и возвращаем указатель
    infile.clear();
    infile.seekg(0);

    std::cout << CYAN << "* Анализ файла: " << absolute_checksum_path.filename().string() << RESET << "\n";

    while (std::getline(infile, line)) {
        line_counter++;

        // 1. Срезаем UTF-8 BOM (он обязан быть строго в самом начале первой строки)
        if (line_counter == 1 && line.size() >= 3) {
            if ((unsigned char)line[0] == 0xEF && (unsigned char)line[1] == 0xBB && (unsigned char)line[2] == 0xBF) {
                line = line.substr(3);
            }
        }

        // 2. Срезаем только перевод строки/возврат каретки. Пробелы и табы —
        //    легальные символы имени файла (ср. sha256sum), их трогать нельзя.
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) {
            line.pop_back();
        }

        // 3. Оптимизированная очистка с начала строки (без побайтового сдвига памяти)
        size_t first_valid = 0;
        while (first_valid < line.size() && (unsigned char)line[first_valid] <= 32) {
            first_valid++;
        }
        if (first_valid > 0) {
            line = line.substr(first_valid);
        }

        if (line.empty()) continue;

        // Строка с экранированным именем помечается ведущим '\' (как в sha256sum).
        bool filename_escaped = false;
        if (line[0] == '\\') {
            filename_escaped = true;
            line.erase(0, 1);
        }

        // 4. Ищем первый пробел/таб после хэша
        size_t space_pos = line.find_first_of(" \t");
        if (space_pos == std::string::npos) {
            std::cout << RED << "Строка " << line_counter << ": Неверный формат (нет разделителя)" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }

        std::string_view raw_hash_part = std::string_view(line).substr(0, space_pos);
        std::string_view rest_part = std::string_view(line).substr(space_pos);

        // Разделитель формата sha256sum — ровно два пробела. Пропускаем строго
        // его, а не все пробелы подряд: иначе имя, начинающееся с пробела
        // ("hash   file" = хэш + 2 пробела + " file"), потеряло бы первый символ.
        // Единственный одиночный пробел/таб тоже допустим (старый формат).
        const size_t name_start =
            (rest_part.size() >= 2 && rest_part[0] == ' ' && rest_part[1] == ' ') ? 2 : 1;
        if (rest_part.size() <= name_start) {
            std::cout << RED << "Строка " << line_counter << ": Неверный формат (отсутствует имя файла)" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }
        std::string_view filename_part = rest_part.substr(name_start);

        // Дополнительный вариант для старых/чужих списков, где разделителей
        // больше: отступаем все ведущие пробелы/табы. Основной вариант
        // (ровно два пробела) проверяется первым, поэтому имена с ведущими
        // пробелами по-прежнему разбираются однозначно. Для экранированных
        // строк fallback не нужен и только исказил бы ведущие пробелы имени.
        std::vector<std::string> filename_candidates;
        if (filename_escaped) {
            auto decoded = lfsr_file_hash::unescape_filename(filename_part);
            if (!decoded) {
                std::cout << RED << "Строка " << line_counter
                          << ": Неверный формат (некорректное экранирование имени)" << RESET << "\n";
                all_files_ok = false;
                files_failed++;
                continue;
            }
            filename_candidates.push_back(std::move(*decoded));
        } else {
            filename_candidates.emplace_back(filename_part);
            const size_t all_sep = rest_part.find_first_not_of(" \t");
            if (all_sep != std::string_view::npos && all_sep > name_start) {
                const std::string_view stripped = rest_part.substr(all_sep);
                if (stripped != filename_part)
                    filename_candidates.emplace_back(stripped);
            }
        }
        const std::string_view display_name = filename_candidates.front();

        // 2. Парсим префикс версии хэша
        auto parsed = lfsr_file_hash::parse_versioned_hash(raw_hash_part);
        if (!parsed.is_valid) {
            std::cout << display_name << ": " << RED << "ИСКАЖЕННАЯ СТРОКА ХЭША" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }

        // 3. Переводим эталонный хэш из строки в u128
        auto expected_hash_opt = lfsr_file_hash::hex_to_u128(parsed.hex_hash);
        if (!expected_hash_opt) {
            std::cout << display_name << ": " << RED << "ОШИБКА ФОРМАТА HEX (требуется 32 символа)" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }
        lfsr_file_hash::u128 expected_hash = *expected_hash_opt;

        // Версию проверяем до обращения к файлу: иначе для отсутствующего
        // файла с неизвестной версией сообщали бы «НЕ НАЙДЕН» вместо
        // «неподдерживаемая версия».
        if (parsed.version == "legacy") {
            // Хэш без префикса: формат до введения версионирования, проверить нельзя.
            std::cout << display_name << ": " << RED
                      << "ХЭШ БЕЗ ПРЕФИКСА ВЕРСИИ (пересоздайте файл контрольных сумм)" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }
        if (parsed.version != lfsr_file_hash::HASH_VERSION_PREFIX) {
            std::cout << display_name << ": " << RED << "НЕПОДДЕРЖИВАЕМАЯ ВЕРСИЯ АЛГОРИТМА (" << parsed.version << ")" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }

        // 4. Строим путь к целевому файлу. Сначала относительно файла сумм
        //    (так список переносим вместе с данными), затем — относительно
        //    текущего каталога (как sha256sum).
        fs::path target_file;
        std::string_view found_name;
        bool found = false;
        for (const std::string &candidate : filename_candidates) {
            const fs::path relative_to_sums = absolute_checksum_path.parent_path() / candidate;
            std::error_code exists_ec;
            if (fs::is_regular_file(relative_to_sums, exists_ec)) {
                target_file = fs::absolute(relative_to_sums);
                found_name = candidate;
                found = true;
                break;
            }
            const fs::path cwd_relative(candidate);
            std::error_code cwd_ec;
            if (fs::is_regular_file(cwd_relative, cwd_ec)) {
                target_file = fs::absolute(cwd_relative);
                found_name = candidate;
                found = true;
                break;
            }
        }
        if (!found) {
            std::cout << display_name << ": " << RED << "НЕ НАЙДЕН" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }

        // 5. Вычисляем реальный хэш файла
        lfsr_file_hash::u128 actual_hash = {0, 0};
        try {
            // Создаем временный прогресс-бар для одного конкретного файла.
            // Передаем размер этого файла. Текст лейбла скрываем, так как статус выведется ниже.
            std::error_code size_ec;
            uint64_t f_size = fs::file_size(target_file, size_ec);
            if (size_ec)
                f_size = 0;
            ProgressBar dummy_bar(f_size, "Checking " + target_file.filename().string());

            // Передаем dummy_bar и смещение 0
            actual_hash = lfsr_file_hash::calculate_file_hash128(target_file, dummy_bar, 0, key);

            // Стираем строчку прогресс-бара, чтобы она не мешала финальному выводу статуса
            std::cerr << "\r\033[K" << std::flush;
        }
        catch (const std::exception& e) {
            std::cerr << "\r\033[K";
            std::cout << found_name << ": " << RED << "ОШИБКА ЧТЕНИЯ ФАЙЛА" << RESET
                      << " (" << e.what() << ")\n";
            all_files_ok = false;
            files_failed++;
            continue;
        }

        // 6. Сравниваем результаты
        if (actual_hash == expected_hash) {
            std::cout << found_name << ": " << GREEN << "ЦЕЛОСТЕН" << RESET << "\n";
            files_successful++;
        } else {
            std::cout << found_name << ": " << RED << "СБОЙ контрольной суммы" << RESET << "\n";
            all_files_ok = false;
            files_failed++;
        }
    }

    const bool read_failed = infile.bad();
    if (read_failed) {
        std::cerr << RED << "Ошибка чтения файла контрольных сумм: "
                  << absolute_checksum_path.string() << RESET << "\n";
        all_files_ok = false;
    }

    // Печатаем красивый финальный отчет
    std::cout << CYAN << "\n=== Итоги проверки ===" << RESET << "\n";
    std::cout << "Всего успешно проверено файлов: " << GREEN << files_successful << RESET << "\n";
    if (files_failed > 0) {
        std::cout << "Файлов с ошибками целостности или формата: " << RED << files_failed << RESET << "\n";
    }

    // Пустой список (или файл из одних пробелов/переводов строк) — это не успех:
    // иначе «проверка» пустого списка молча возвращала бы 0.
    if (files_successful == 0 && files_failed == 0) {
        if (!read_failed)
            std::cout << RED << "Файл контрольных сумм пуст (нет ни одной суммы)." << RESET << "\n";
        return false;
    }

    return all_files_ok;
}


int main(int argc, char *argv[])
{
    try
    {
#ifdef _WIN32
        // Принудительно устанавливаем UTF-8 для корректного вывода в Windows Terminal
        SetConsoleOutputCP(CP_UTF8);
        SetConsoleCP(CP_UTF8);
#endif

        auto print_help = []()
        {
            std::cout << "lfsr128sum " << PROJECT_VERSION << "\n";
            std::cout << "Использование:\n"
                      << "  lfsr128sum <файл1> [файл2 ...] [опции]   Вычислить хэш одного или нескольких файлов\n"
                      << "  lfsr128sum -c | --check <файл> [...]      Проверить файлы по контрольным суммам\n\n"
                      << "Опции (порядок не важен; после \"--\" идут только имена файлов):\n"
                      << "  -o, --output <файл>     Записать результат напрямую в указанный файл (не с --check)\n"
                      << "  -k, --key <hex>         MAC-режим: секретный ключ в hex (1..64 байта)\n"
                      << "  --key-file <файл|->     MAC-режим: секретный ключ из файла или stdin\n"
                      << "  --test                  Запустить тесты корректности, эквивалентности SIMD и покрытия\n"
                      << "  --bench                 Запустить бенчмарк производительности алгоритма на ОЗУ\n"
                      << "  --version               Вывести версию программы\n\n"
                      << "Значение длинных опций можно писать через '=' (--key=ab12, --output=sums).\n"
                      << "Коды возврата: 0 — успех (в --check: все суммы сошлись), 1 — ошибка,\n"
                      << "расхождение или неполная обработка списка файлов.\n\n"
                      << "MAC-режим: тот же алгоритм с секретным ключом. Суммы, посчитанные\n"
                      << "с ключом, нельзя ни проверить, ни подделать без того же ключа.\n"
                      << "Ключ дополняется нулями до 64 байт: пароль сначала прогоните через\n"
                      << "KDF (argon2/scrypt) и возьмите 32 байта.\n"
                      << "Ключ из stdin: --key-file - (один завершающий перевод строки\n"
                      << "отбрасывается); --key виден в ps и истории shell — для скриптов\n"
                      << "он не годится.\n";
        };

        cli::options opt;
        if (!cli::parse(argc, argv, opt))
            return 1;

        if (opt.m_mode == cli::mode::help || argc < 2)
        {
            print_help();
            return 0;
        }

        if (opt.m_mode == cli::mode::version)
        {
            std::cout << "lfsr128sum version " << PROJECT_VERSION << std::endl;
            return 0;
        }

        if (opt.m_mode == cli::mode::test)
        {
            LFSRTestSuite suite;
            return suite.run_all() ? 0 : 1;
        }

        if (opt.m_mode == cli::mode::bench)
        {
            LFSRTestSuite suite;
            suite.run_lfsr_benchmark();
            return 0;
        }

        // Keyed-режим (MAC): --key / --key-file действуют в обоих режимах.
        std::optional<lfsr_hash::key_ctx> key_opt;
        if (!cli::make_key_ctx(opt, key_opt))
            return 1;
        const lfsr_hash::key_ctx *key = key_opt ? &*key_opt : nullptr;

        // РЕЖИМ ПРОВЕРКИ ФАЙЛОВ КОНТРОЛЬНЫХ СУММ
        if (opt.m_mode == cli::mode::check)
        {
            if (opt.files.empty())
            {
                std::cerr << "Ошибка: Не указан файл с контрольными суммами.\n";
                return 1;
            }
            if (key)
                std::cerr << "MAC-режим: проверка контрольных сумм с секретным ключом.\n";

            bool success = true;
            for (const auto &checksum_path : opt.files)
                success = verify_checksum_file(checksum_path, key) && success;
            return success ? 0 : 1;
        }

        // ====================================================================
        // РЕЖИМ РАСЧЕТА ХЭШЕЙ ДЛЯ МНОЖЕСТВА ФАЙЛОВ
        // ====================================================================

        if (opt.files.empty())
        {
            std::cerr << "Ошибка: Не указаны входные файлы для расчета хэша.\n";
            return 1;
        }

        // ШАГ 1: Жесткая проверка путей на совпадение (Защита от самозатирания)
        std::vector<fs::path> valid_files;
        uint64_t total_bytes_to_process = 0;
        size_t missing_inputs = 0;

        // Принудительно нормализуем выходной путь, приводя его слэши к системному виду Windows
        const fs::path abs_output_path = opt.output
            ? fs::absolute(*opt.output).lexically_normal()
            : fs::path();

        for (const auto& file_path : opt.files)
        {
            fs::path abs_file_path = fs::absolute(file_path).lexically_normal(); // Нормализуем слэши входного пути

            if (opt.output)
            {
                bool is_same_file = false;

                // 1. Проверка по нормализованной строке пути (с учетом исправленных слэшей)
                if (abs_file_path == abs_output_path) {
                    is_same_file = true;
                }
                // 2. Если файл вывода уже существует, делаем железную проверку через ОС
                else {
                    std::error_code eq_ec;
                    if (fs::exists(abs_file_path, eq_ec) && fs::exists(abs_output_path, eq_ec)) {
                        std::error_code cmp_ec;
                        if (fs::equivalent(abs_file_path, abs_output_path, cmp_ec)) {
                            is_same_file = true;
                        }
                    }
                }

                if (is_same_file) {
                    std::cerr << "\n\033[31mКритическая ошибка: Выходной файл \"" << opt.output->string()
                              << "\" совпадает с входным файлом \"" << file_path.string() << "\"!\n"
                              << "Операция полностью заблокирована во избежание уничтожения данных.\033[0m\n";
                    return 1;
                }
            }

            std::error_code size_ec;
            if (fs::is_regular_file(file_path, size_ec)) {
                valid_files.push_back(file_path);
                const auto file_size = fs::file_size(file_path, size_ec);
                if (!size_ec)
                    total_bytes_to_process += file_size;
            } else {
                std::cerr << "Предупреждение: Файл не найден или недоступен: " << file_path.string() << "\n";
                ++missing_inputs;
            }
        }

        if (valid_files.empty()) {
            std::cerr << "Ошибка: Нет доступных файлов для расчета хэша.\n";
            return 1;
        }

        // ШАГ 2: Инициализация сквозного прогресс-бара
        ProgressBar bar(total_bytes_to_process, "Hashing");
        if (key)
            std::cerr << "MAC-режим: суммы считаются с секретным ключом.\n";
        uint64_t overall_processed_bytes = 0;

        std::stringstream all_results;
        size_t successful_hashes = 0;
        size_t failed_hashes = 0;

        // Обрабатываем каждый валидный файл из пачки
        for (const auto& file_path : valid_files) {
            bar.set_label("Hashing " + file_path.filename().string());

            try {
                // Вызываем оптимизированную функцию хэширования
                lfsr_file_hash::u128 total_hash = lfsr_file_hash::calculate_file_hash128(file_path, bar, overall_processed_bytes, key);

                // Накапливаем строковый результат хэша в буфер.
                // Путь пишется в том виде, в каком его передали: иначе
                // --check не найдёт файл из подкаталога. Спецсимволы имени
                // (\, LF, CR) экранируются, а строка помечается ведущим '\'.
                const std::string raw_name = file_path.string();
                const bool escaped = lfsr_file_hash::filename_needs_escape(raw_name);
                all_results << (escaped ? "\\" : "")
                            << lfsr_file_hash::HASH_VERSION_PREFIX
                            << std::hex << std::setw(16) << std::setfill('0') << total_hash.first
                            << std::setw(16) << std::setfill('0') << total_hash.second
                            << std::dec << "  "
                            << (escaped ? lfsr_file_hash::escape_filename(raw_name) : raw_name)
                            << "\n";

                successful_hashes++;

                std::error_code size_ec;
                const auto file_size = fs::file_size(file_path, size_ec);
                if (!size_ec)
                    overall_processed_bytes += file_size;
            }
            catch (const std::exception &e) {
                std::cerr << "\r\033[K" << "Ошибка: " << file_path.string() << ": " << e.what() << "\n";
                failed_hashes++;
                // Если файл в пачке сломался, сдвигаем прогресс, чтобы шкала не дергалась
                std::error_code size_ec;
                const auto file_size = fs::file_size(file_path, size_ec);
                if (!size_ec)
                    overall_processed_bytes += file_size;
            }
        }

        bar.finish(); // Закрываем общий прогресс-бар (перенос каретки)

        if (successful_hashes == 0) {
            std::cerr << "Ошибка: Не удалось рассчитать хэш ни для одного файла.\n";
            return 1;
        }

        std::string final_output_str = all_results.str();

        // ШАГ 3: Запись итогов
        if (opt.output) {
            // Режим ios::binary гарантирует, что Windows-рантайм запишет честный UTF-8 без BOM и скрытых \r
            const fs::path &output_file = *opt.output;
            std::ofstream outfile(output_file, std::ios::out | std::ios::binary);
            if (!outfile.is_open()) {
                std::cerr << "Ошибка записи в файл: " << output_file.string() << "\n";
                return 1;
            }
            outfile << final_output_str;
            outfile.flush();
            if (!outfile) {
                std::cerr << "Ошибка записи в файл: " << output_file.string() << "\n";
                return 1;
            }
            std::cout << "* Успешно обработано файлов: " << successful_hashes
                      << ". Результаты сохранены в: " << output_file.string() << "\n";
        } else {
            // Если ключ -o не задан, выводим накопленный текстовый результат в стандартный консольный поток
            std::cout << final_output_str;
        }

        // Неполная пачка — это не успех: иначе CI получит код 0 с дырой в списке сумм.
        if (missing_inputs != 0 || failed_hashes != 0) {
            std::cerr << "Ошибка: не все файлы обработаны (пропущено входов: " << missing_inputs
                      << ", сбоев хэширования: " << failed_hashes << ").\n";
            return 1;
        }
    }
    catch (const std::exception &e)
    {
        std::cerr << "Критическая ошибка в main: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
