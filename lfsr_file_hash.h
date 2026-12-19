#pragma once

#include <array>
#include <charconv>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <memory>
#include <mutex>
#include <new>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>

#include "lfsr_hash.h"
#include "progress_bar.h"

/**
 * @brief Счётный семафор на mutex + condition_variable.
 * @details Замена std::counting_semaphore: в используемой среде (llvm-mingw)
 * штатный семафор даёт задержку порядка миллисекунд на переключение потока,
 * из-за чего конвейер чтения/хэширования теряет в разы больше, чем считает.
 */
class fast_semaphore
{
public:
    explicit fast_semaphore(int initial) : m_count(initial) {}

    void acquire()
    {
        std::unique_lock<std::mutex> lk(m_mutex);
        m_cv.wait(lk, [this] { return m_count > 0; });
        --m_count;
    }

    void release()
    {
        {
            std::lock_guard<std::mutex> lk(m_mutex);
            ++m_count;
        }
        m_cv.notify_one();
    }

private:
    std::mutex m_mutex;
    std::condition_variable m_cv;
    int m_count;
};

namespace lfsr_file_hash {

using namespace lfsr_hash;

// Локальный псевдоним: не протекает в глобальное пространство имён заголовка.
namespace fs = std::filesystem;

/// Размер буфера конвейера чтения/хэширования (8 МиБ).
inline constexpr std::size_t CHUNK_SIZE = 8 * 1024 * 1024;

constexpr std::string_view HASH_VERSION_PREFIX = "$lfsr128$v5$";

/// Нужно ли экранировать имя файла в строке списка сумм.
inline bool filename_needs_escape(std::string_view name)
{
    return name.find_first_of("\\\n\r") != std::string_view::npos;
}

/// Экранировать `\`, LF и CR в имени файла (формат списка сумм).
inline std::string escape_filename(std::string_view name)
{
    std::string out;
    out.reserve(name.size());
    for (const char c : name)
    {
        switch (c)
        {
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        default: out += c; break;
        }
    }
    return out;
}

/// Обратное преобразование к escape_filename(); nullopt при битой escape-последовательности.
inline std::optional<std::string> unescape_filename(std::string_view escaped)
{
    std::string out;
    out.reserve(escaped.size());
    for (size_t i = 0; i < escaped.size(); ++i)
    {
        if (escaped[i] != '\\')
        {
            out += escaped[i];
            continue;
        }
        if (i + 1 >= escaped.size())
            return std::nullopt;
        switch (escaped[++i])
        {
        case '\\': out += '\\'; break;
        case 'n': out += '\n'; break;
        case 'r': out += '\r'; break;
        default: return std::nullopt;
        }
    }
    return out;
}

// Структура для результата парсинга строки хэша
struct ParsedHash {
    std::string_view version;
    std::string_view hex_hash;
    bool is_valid = false;
};

// Извлечение версии алгоритма из строки
inline ParsedHash parse_versioned_hash(std::string_view full_hash_str) {
    ParsedHash result;
    if (full_hash_str.starts_with("$lfsr128$")) {
        size_t version_end = full_hash_str.find('$', 9); // Ищем закрывающий '$' после $lfsr128$
        if (version_end != std::string_view::npos) {
            result.version = full_hash_str.substr(0, version_end + 1);
            result.hex_hash = full_hash_str.substr(version_end + 1);
            result.is_valid = true;
            return result;
        }
    }
    // Обратная совместимость на случай, если префикса нет (чистый hex)
    result.version = "legacy";
    result.hex_hash = full_hash_str;
    result.is_valid = (full_hash_str.size() == 32); // Длина u128 в hex
    return result;
}

// Конвертация строки hex в структуру u128
inline std::optional<u128> hex_to_u128(std::string_view hex_str) {
    if (hex_str.size() != 32) return std::nullopt;

    u128 result;
    auto part1 = hex_str.substr(0, 16);
    auto part2 = hex_str.substr(16, 16);

    // Используем быстрый и безопасный std::from_chars из C++17
    auto res1 = std::from_chars(part1.data(), part1.data() + part1.size(), result.first, 16);
    auto res2 = std::from_chars(part2.data(), part2.data() + part2.size(), result.second, 16);

    // from_chars возвращает errc{} и при частичном разборе («12zz» -> 0x12),
    // поэтому дополнительно требуем, чтобы он съел всю половину строки.
    if (res1.ec != std::errc{} || res2.ec != std::errc{} ||
        res1.ptr != part1.data() + part1.size() ||
        res2.ptr != part2.data() + part2.size()) {
        return std::nullopt;
    }
    return result;
}

/// Освобождение буфера, выделенного через выровненный operator new.
struct aligned_free_deleter
{
    void operator()(std::uint8_t *p) const noexcept
    {
        ::operator delete(p, std::align_val_t{64});
    }
};

/**
 * @brief Выделить буфер, выровненный под 64 байта.
 * @details Используется C++17 aligned new: парный operator delete определён
 * стандартом, размер не обязан быть кратным выравниванию, а nullptr при
 * успешном выделении не возвращается (даже для size == 0).
 * @throws std::bad_alloc если памяти нет (вместо span{nullptr, N}).
 */
inline std::uint8_t *alloc_aligned(std::size_t size)
{
    return static_cast<std::uint8_t *>(::operator new(size, std::align_val_t{64}));
}

/// Закрытие FILE* (RAII: файл не утечёт ни на исключении, ни на раннем return).
struct file_closer
{
    void operator()(std::FILE *f) const noexcept
    {
        if (f)
            std::fclose(f);
    }
};

// Функция принимает путь к файлу, ProgressBar по ссылке и смещение по байтам, и возвращает u128 хэш.
// Если передан key, считается MAC: иначе — обычная контрольная сумма.
// @throws std::runtime_error если файл недоступен, не открылся или чтение завершилось ошибкой I/O.
inline u128 calculate_file_hash128(const fs::path& p, ProgressBar& bar, uint64_t overall_offset,
                                   const lfsr_hash::key_ctx* key = nullptr) {
    std::error_code ec;
    if (!fs::is_regular_file(p, ec)) {
        throw std::runtime_error("Файл не найден или недоступен.");
    }

    std::unique_ptr<std::FILE, file_closer> file;
#ifdef _WIN32
    // 'S' внутри режима просит Windows кэшировать файл под последовательный доступ.
    // Широкий путь (_wfopen) нужен, чтобы имя не зависело от ANSI-кодовой страницы.
    file.reset(_wfopen(p.wstring().c_str(), L"rbS"));
    if (!file)
        file.reset(_wfopen(p.wstring().c_str(), L"rb")); // на случай, если 'S' не подошёл
#else
    file.reset(std::fopen(p.string().c_str(), "rb"));
#endif

    if (!file) throw std::runtime_error("Не удалось открыть файл.");
    std::FILE *f = file.get();

    auto bufferA_sptr = std::unique_ptr<uint8_t, aligned_free_deleter>(alloc_aligned(CHUNK_SIZE));
    auto bufferB_sptr = std::unique_ptr<uint8_t, aligned_free_deleter>(alloc_aligned(CHUNK_SIZE));
    std::span<uint8_t> bufferA(bufferA_sptr.get(), CHUNK_SIZE);
    std::span<uint8_t> bufferB(bufferB_sptr.get(), CHUNK_SIZE);

    // Состояние буферов. Семафоры can_read/can_process задают порядок
    // «запись -> публикация -> чтение», но атомарные ячейки дополнительно
    // страхуют от гонки, если протокол обмена когда-нибудь изменят.
    std::array<std::atomic<size_t>, 2> bytesInBuffer{};
    std::array<std::atomic<bool>, 2> isLastBuffer{};

    fast_semaphore can_read{2};
    fast_semaphore can_process{0};

    u128 total_hash = {0, 0};
    bool read_error = false;

    // Исключение из потока consumer нельзя выпускать наружу: std::thread
    // вызовет std::terminate. Ловим его, запоминаем и перебрасываем в
    // вызывающем потоке после join.
    std::exception_ptr consumer_error;
    std::atomic<bool> consumer_failed{false};

    lfsr_hash::hasher local_hasher;
    if (key)
        local_hasher.set_key(*key);

    // Поток ПРОЦЕССОРА (Consumer)
    std::thread consumer([&]() {
        try {
            uint64_t file_hashed_bytes = 0;
            size_t consumer_index = 0; // Процессор имеет свой личный строгий индекс окна: 0, 1, 0, 1...

            while (true) {
                can_process.acquire(); // Ждем, пока диск заполнит буфер с индексом consumer_index

                // Ноль — особое значение: производитель закончил (EOF или ошибка).
                // Никаких отдельных флагов готовности и повторных чтений массива нет.
                const size_t currentBytes = bytesInBuffer[consumer_index].load();
                if (currentBytes == 0) break;

                auto& currentBuf = (consumer_index == 0) ? bufferA : bufferB;
                const bool currentLast = isLastBuffer[consumer_index].load();

                // Один потоковый проход: ни дополнения нулями, ни солей на блок,
                // ни XOR блочных хэшей. Состояние и длина живут внутри hasher.
                local_hasher.update(std::as_bytes(currentBuf.subspan(0, currentBytes)));

                file_hashed_bytes += currentBytes;
                bar.update(overall_offset + file_hashed_bytes);

                // Освобождаем буфер и передаем ход диску
                bytesInBuffer[consumer_index].store(0);

                // Переключаем индекс процессора строго на следующий буфер (0 -> 1 -> 0)
                consumer_index = (consumer_index + 1) % 2;

                can_read.release();
                if (currentLast) break;
            }

            // Финализация: полная длина + нелинейное слагаемое + одна 128-битная финализация.
            total_hash = local_hasher.finish();
        } catch (...) {
            consumer_error = std::current_exception();
            consumer_failed.store(true);
            // Будим производителя, если он ждёт свободный буфер: иначе он
            // навсегда останется в can_read.acquire().
            can_read.release();
        }
    });

    size_t producer_index = 0; // Диск имеет свой собственный строгий индекс: 0, 1, 0, 1...

    // Главный поток — Чтение (Producer)
    for (;;) {
        can_read.acquire(); // Ждем, пока освободится буфер с индексом producer_index

        // Процессор мог упасть с исключением: дальше читать незачем.
        if (consumer_failed.load()) break;

        auto &targetBuf = (producer_index == 0) ? bufferA : bufferB;

        const size_t read = std::fread(targetBuf.data(), 1, CHUNK_SIZE, f);
        // ferror отличает ошибку I/O от нормального EOF: в первом случае
        // хэшировать обрезанные данные нельзя.
        read_error = (std::ferror(f) != 0);

        // Публикуем и длину, и признак последнего буфера. При read == 0
        // длина 0 сама служит сигналом завершения для consumer.
        bytesInBuffer[producer_index].store(read);
        isLastBuffer[producer_index].store(read < CHUNK_SIZE);

        can_process.release(); // Сигнализируем процессору, что буфер готов

        if (read < CHUNK_SIZE) break;

        producer_index = (producer_index + 1) % 2;
    }

    // Джойн обязателен до throw: иначе деструктор std::thread вызовет std::terminate.
    if (consumer.joinable()) consumer.join();

    // Ошибка процессора важнее: она объясняет, почему чтение могло прерваться.
    if (consumer_error)
        std::rethrow_exception(consumer_error);

    if (read_error)
        throw std::runtime_error("Ошибка чтения файла (I/O error)");

    return total_hash;
}

} // namespace lfsr_file_hash
