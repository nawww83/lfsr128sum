#pragma once

#include <iostream>
#include <vector>
#include <array>
#include <span>
#include <string>
#include <string_view>
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <stdexcept>

#include "timer.h"
#include "hardcores.h"
#include "lfsr_hash.h"
#include "lfsr_file_hash.h"
#include "io_utils.h"
// VERSION_INT приходит из version.h (генерируется из version.h.in).
#include "version.h"

class LFSRTestSuite
{
    int total = 0;
    int passed = 0;

    // ANSI-коды для красоты в терминале
    const std::string_view RESET = "\033[0m";
    const std::string_view RED = "\033[31m";
    const std::string_view GREEN = "\033[32m";
    const std::string_view CYAN = "\033[36m";
    const std::string_view GOLD = "\033[33m";

    // Параметры Golden Hash
    // Вектор намеренно включает два 512-байтных слитных блока (то есть
    // два перекрёстных перемешивания полос фолда), 16-байтовый остаток и
    // побайтовый хвост, чтобы эталон фиксировал всю цепочку обработки.
    static constexpr size_t GOLDEN_M = 1037;
    static constexpr lfsr_hash::u128 GOLDEN_EXPECTED
    {
        13340140972474023059ull, 674716480868083227ull
    };

    void report(std::string_view name, bool ok, std::string_view expected = "", std::string_view actual = "")
    {
        total++;
        if (ok)
            passed++;

        std::cout << "[" << (ok ? GREEN : RED) << (ok ? "OK  " : "FAIL") << RESET << "] " << name;
        if (!actual.empty())
            std::cout << " -> " << GOLD << actual << RESET;
        std::cout << "\n";

        if (!ok && !expected.empty())
        {
            std::cout << "      " << CYAN << "Expected: " << RESET << expected << "\n";
            std::cout << "      " << RED << "Actual:   " << RESET << actual << "\n";
        }
    }

    /// Форматирование без <format> (GCC 11 и другие без std::format).
    static std::string fixed2(double v)
    {
        char buf[64];
        std::snprintf(buf, sizeof buf, "%.2f", v);
        return std::string(buf);
    }

    // Превращает состояние {1, 0, 2...} в строку "1 0 2..."
    std::string state_to_string(const auto &state)
    {
        std::string res;
        for (auto v : state)
        {
            res += std::to_string(static_cast<int>(v)) + " ";
        }
        return res;
    }

public:
    /**
     * @brief Прогнать весь набор тестов.
     * @return true, если все тесты прошли (нужно для кода возврата CLI/CTest).
     */
    bool run_all()
    {
        std::cout << CYAN << "=== Starting LFSR Test Suite ===" << RESET << "\n\n";

        test_scalar_and_simd_equivalency();
        test_scalar_and_simd_equivalency_overflowed_input();

        test_simd_consistency();
        test_block_simd_consistency();
        test_simd_consistency_overflowed_input();
        test_simd_block_consistency_overflowed_input();

        test_fused_blocks();
        test_fused_salt_matches_power_by();
        test_simd_step_equivalency();

        run_coverage_test<lfsr8::u32>("32-bit Hash Coverage");
        run_coverage_test<lfsr8::u64>("64-bit Hash Coverage");

        run_period_check();

        test_golden_hash();
        test_start_prototype_matches_salt();
        test_salt_injectivity();
        test_fold_lane_mixing();
        test_fold_output_rank();

        test_mac_known_answer();
        test_mac_key_avalanche();
        test_mac_streaming_matches_oneshot();
        test_mac_key_lengths();
        test_mac_key_length_binding();
        test_hasher_guards();
        test_set_state_normalization();
        test_linear_injection_attack();
        test_streaming_consistency();
        test_length_binding();
        test_zero_salt_does_not_reset();

        test_lfsr_next_back_boundary_inputs();
        test_set_K_rebuilds_matrices();
        test_zero_coefficient_rejected();
        test_non_coprime_coefficient_rejected();
        test_hash_list_parsing();
        test_io_utils_bounds();
        test_file_hash_pipeline();
        test_file_pipeline_exception_propagation();

        bool all_ok = (passed == total);
        std::cout << "\n"
                  << (all_ok ? GREEN : RED) << "=== SUMMARY: "
                  << passed << "/" << total << " tests passed ===" << RESET << "\n";
        return all_ok;
    }

    void test_scalar_and_simd_equivalency()
    {
        lfsr_hash::gens g_simd, g_scalar;
        g_simd.reset();
        g_scalar.reset();

        alignas(16) uint8_t raw[16];
        for (int i = 0; i < 16; ++i)
            raw[i] = (i * 23 + 7) % 251;
        lfsr8::block128 block = lfsr8::load_block128(raw);

        g_simd.g_251x4.next_simd_block(block);

        alignas(16) uint16_t vals[8];
        lfsr8::block_to_words(block, vals);
        for (int i = 0; i < 4; ++i)
            g_scalar.g_251x4.next(vals[i], vals[i + 4]);

        auto s_simd = g_simd.g_251x4.get_state();
        auto s_scalar = g_scalar.g_251x4.get_state();
        bool ok = (s_simd == s_scalar);

        report("Scalar vs SIMD Equivalency", ok,
               state_to_string(s_scalar),
               state_to_string(s_simd));
    }

    void test_scalar_and_simd_equivalency_overflowed_input()
    {
        lfsr_hash::gens g_simd, g_scalar;
        g_simd.reset();
        g_scalar.reset();

        alignas(16) uint8_t raw[16];
        for (int i = 0; i < 16; ++i)
            raw[i] = 255 - i;
        lfsr8::block128 block = lfsr8::load_block128(raw);

        g_simd.g_251x4.next_simd_block(block);

        alignas(16) uint16_t vals[8];
        lfsr8::block_to_words(block, vals);
        for (int i = 0; i < 4; ++i)
            g_scalar.g_251x4.next(vals[i], vals[i + 4]);

        auto s_simd = g_simd.g_251x4.get_state();
        auto s_scalar = g_scalar.g_251x4.get_state();
        bool ok = (s_simd == s_scalar);

        report("Scalar vs SIMD Equivalency for overflowed input", ok,
               state_to_string(s_scalar),
               state_to_string(s_simd));
    }

    void test_simd_consistency_overflowed_input()
    {
        lfsr_hash::gens g_simd, g_scalar;
        g_simd.reset();
        g_scalar.reset();

        alignas(16) uint8_t raw[16];
        for (int i = 0; i < 16; ++i)
            raw[i] = 255 - i;
        lfsr8::block128 block = lfsr8::load_block128(raw);

        alignas(16) uint16_t vals[8];
        lfsr8::block_to_words(block, vals);
        for (int i = 0; i < 4; ++i)
            g_scalar.g_251x4.next(vals[i], vals[i + 4]);
        for (int i = 4 - 1; i >= 0; --i)
            g_scalar.g_251x4.back(vals[i], vals[i + 4]);

        for (int i = 0; i < 4; ++i)
            g_simd.g_251x4.next_simd(vals[i], vals[i + 4]);
        for (int i = 4 - 1; i >= 0; --i)
            g_simd.g_251x4.back_simd(vals[i], vals[i + 4]);

        auto s_simd = g_simd.g_251x4.get_state();
        auto s_scalar = g_scalar.g_251x4.get_state();
        bool ok = (s_simd == s_scalar) && (s_simd == lfsr8::u16x8{1, 0, 0, 0, 1, 0, 0, 0});

        report("SIMD Next/Back Consistency for overflowed input", ok,
               state_to_string(s_scalar),
               state_to_string(s_simd));
    }

    void test_simd_block_consistency_overflowed_input()
    {
        lfsr_hash::gens g_simd, g_scalar;
        g_simd.reset();
        g_scalar.reset();

        alignas(16) uint8_t raw[16];
        for (int i = 0; i < 16; ++i)
            raw[i] = 255 - i;
        lfsr8::block128 block = lfsr8::load_block128(raw);

        g_simd.g_251x4.next_simd_block(block);
        g_simd.g_251x4.back_simd_block(block);

        alignas(16) uint16_t vals[8];
        lfsr8::block_to_words(block, vals);
        for (int i = 0; i < 4; ++i)
            g_scalar.g_251x4.next(vals[i], vals[i + 4]);
        for (int i = 4 - 1; i >= 0; --i)
            g_scalar.g_251x4.back(vals[i], vals[i + 4]);

        auto s_simd = g_simd.g_251x4.get_state();
        auto s_scalar = g_scalar.g_251x4.get_state();
        bool ok = (s_simd == s_scalar) && (s_simd == lfsr8::u16x8{1, 0, 0, 0, 1, 0, 0, 0});

        report("Block SIMD Consistency for overflowed input", ok,
               state_to_string(s_scalar),
               state_to_string(s_simd));
    }

    /**
     * @brief Линейная загрузка входа так же, как в hasher: слитные блоки
     * по 512 байт + остаток через process_remainder().
     */
    static void ingest_fast(lfsr_hash::gens &g, std::span<const std::byte> input)
    {
        constexpr size_t B = lfsr8::LFSR_fused_2x4<251, 241>::BLOCK_BYTES;
        const size_t nblocks = input.size() / B;
        if (nblocks > 0)
        {
            lfsr_hash::gens::fused_engine().process_blocks(
                input.data(), nblocks,
                g.g_251x4.state_ref(), g.g_241x4.state_ref());
        }
        lfsr_hash::process_remainder(g, input.subspan(nblocks * B));
    }

    /**
     * @brief Скалярный эталон обработки входа (семантика next()).
     */
    static void process_input_scalar(lfsr_hash::gens &g, std::span<const std::byte> input)
    {
        const size_t n = input.size();
        if (n == 0) return;
        size_t i = 0;
        size_t j = n;

        for (; i + 16 <= n; i += 16)
        {
            for (int s = 0; s < 4; ++s)
            {
                const uint16_t lo = static_cast<uint16_t>(
                    static_cast<uint8_t>(input[i + 2 * s]) |
                    (static_cast<uint16_t>(static_cast<uint8_t>(input[i + 2 * s + 1])) << 8));
                const uint16_t hi = static_cast<uint16_t>(
                    static_cast<uint8_t>(input[i + 8 + 2 * s]) |
                    (static_cast<uint16_t>(static_cast<uint8_t>(input[i + 8 + 2 * s + 1])) << 8));

                g.g_251x4.next(lo, hi);
                g.g_241x4.next(static_cast<uint16_t>(~lo), static_cast<uint16_t>(~hi));
            }
        }

        while (i < j)
        {
            const uint16_t val_l = static_cast<uint8_t>(input[i]);
            const uint16_t val_r = (i + 1 < j) ? static_cast<uint8_t>(input[j - 1]) : 0;

            g.g_251x4.next(val_l, val_r);
            g.g_241x4.next(static_cast<uint16_t>(~val_r), static_cast<uint16_t>(~val_l));

            i++;
            if (j > i)
                j--;
        }

    }

    /**
     * @brief Проверка слитного AVX2-прохода против скалярного эталона.
     * @details Покрывает длины, кратные и некратные размеру блока, а также
     * все ветки хвоста (16-байтовый остаток и побайтовый остаток).
     */
    void test_fused_blocks()
    {
        static const size_t lens[] = {
            1, 2, 3, 15, 16, 17, 31, 47, 63, 64, 65, 79, 127, 128, 129,
            191, 192, 255, 256, 1000, 4096, 65535, 65536, 65537};

        bool ok = true;
        std::string fail_len = "-";

        for (size_t len : lens)
        {
            std::vector<uint8_t> data(len);
            uint32_t x = 123456789u + static_cast<uint32_t>(len);
            for (size_t k = 0; k < len; ++k)
            {
                x = x * 1664525u + 1013904223u;
                data[k] = static_cast<uint8_t>(x >> 24);
            }

            lfsr_hash::gens g_fast, g_ref;
            g_fast.reset();
            g_ref.reset();
            g_fast.add_salt({5, 7, 9});
            g_ref.add_salt({5, 7, 9});

            const auto view = std::as_bytes(std::span<const uint8_t>(data));
            ingest_fast(g_fast, view);
            process_input_scalar(g_ref, view);

            if (!(g_fast.g_251x4.get_state() == g_ref.g_251x4.get_state()) ||
                !(g_fast.g_241x4.get_state() == g_ref.g_241x4.get_state()))
            {
                ok = false;
                fail_len = std::to_string(len);
                break;
            }
        }

        report("Fused engine (AVX2/SSE) vs scalar reference", ok,
               "all lengths match",
               ok ? "all lengths match" : ("mismatch at len " + fail_len));
    }

    /**
     * @brief Слитное возведение в степень в `add_salt` обязано побитно
     * совпадать с раздельными `power_by` для обоих генераторов.
     * @details v5 применяет соль к состояниям 251-й и 241-й пар одним
     * 256-битным проходом (LFSR_fused_exp). Здесь та же соль применяется
     * по отдельности, и состояния сравниваются после каждой соли.
     */
    void test_fused_salt_matches_power_by()
    {
        lfsr_hash::gens fused, plain;
        fused.reset();
        plain.reset();

        std::array<uint8_t, 128> data;
        for (size_t i = 0; i < data.size(); ++i)
            data[i] = static_cast<uint8_t>(i * 71 + 13);
        const auto view = std::as_bytes(std::span(data));
        ingest_fast(fused, view);
        ingest_fast(plain, view);

        bool ok = true;
        const lfsr_hash::salt salts[] = {lfsr_hash::S0, lfsr_hash::S1,
                                         lfsr_hash::S2};
        for (const auto &s : salts)
        {
            fused.add_salt(s);

            plain.g_251x4.next_simd(s.s0);
            plain.g_241x4.next_simd(s.s1);
            plain.g_251x4.power_by(s.q);
            plain.g_241x4.power_by(s.q);

            if (!(fused.g_251x4.get_state() == plain.g_251x4.get_state()) ||
                !(fused.g_241x4.get_state() == plain.g_241x4.get_state()))
                ok = false;
        }

        report("Fused salt vs separate power_by", ok,
               "all salts match", ok ? "all salts match" : "MISMATCH");
    }

    /**
     * @brief Проверка одиночного SIMD-шага против скалярного next().
     * @details Важно, что состояние уже не единичное: иначе обратная связь
     * равна нулю и переполнение входа не проявляется.
     */
    void test_simd_step_equivalency()
    {
        lfsr_hash::gens g_simd, g_scalar;
        g_simd.reset();
        g_scalar.reset();
        for (int i = 0; i < 37; ++i)
        {
            g_simd.g_251x4.next(i, i + 3);
            g_scalar.g_251x4.next(i, i + 3);
        }

        uint32_t x = 1;
        bool ok = true;
        for (int i = 0; i < 4096; ++i)
        {
            x = x * 1664525u + 1013904223u;
            const uint16_t inp1 = static_cast<uint16_t>(x);
            const uint16_t inp2 = static_cast<uint16_t>(x >> 16);

            g_simd.g_251x4.next_simd(inp1, inp2);
            g_scalar.g_251x4.next(inp1, inp2);

            if (!(g_simd.g_251x4.get_state() == g_scalar.g_251x4.get_state()))
            {
                ok = false;
                break;
            }
        }

        report("SIMD step vs scalar next", ok, "match", ok ? "match" : "mismatch");
    }

    void test_simd_consistency()
    {
        lfsr_hash::gens gen;
        gen.reset();
        const auto s0 = gen.g_251x4.get_state();

        for (int i = 0; i < 8; ++i)
            gen.g_251x4.next_simd(i, i + 1);
        for (int i = 8 - 1; i >= 0; --i)
            gen.g_251x4.back_simd(i, i + 1);

        const auto s_final = gen.g_251x4.get_state();

        report("SIMD Next/Back Consistency",
               s_final == s0,
               state_to_string(s0),
               state_to_string(s_final));
    }

    void test_block_simd_consistency()
    {
        lfsr_hash::gens gen;
        gen.reset();
        const auto s0 = gen.g_251x4.get_state();

        alignas(16) uint8_t raw[16] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16};
        lfsr8::block128 block = lfsr8::load_block128(raw);

        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);
        gen.g_251x4.next_simd_block(block);

        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);
        gen.g_251x4.back_simd_block(block);

        const auto s_final = gen.g_251x4.get_state();

        report("Block SIMD Consistency",
               s_final == s0,
               state_to_string(s0),
               state_to_string(s_final));
    }

    template <typename HashT>
    void run_coverage_test(std::string_view label)
    {
        io_u::io_utils io;
        constexpr int M = 64 * 4;
        std::array<uint8_t, M> buff;
        buff.fill(0);

        const size_t total_attempts = 256 + 65536;

        std::vector<HashT> hashes;
        hashes.reserve(total_attempts);

        auto fill_hashes = [&](int count, uint64_t base)
        {
            for (int i = 0; i < count; ++i)
            {
                io.copy_to_mem(base + static_cast<uint64_t>(i), buff);
                const auto h = lfsr_hash::hash128(std::as_bytes(std::span(buff)));
                hashes.push_back(static_cast<HashT>(h.first));
            }
        };

        fill_hashes(256, 0);
        fill_hashes(65536, 256);

        // Считаем уникальные элементы через сортировку
        std::sort(hashes.begin(), hashes.end());
        auto last = std::unique(hashes.begin(), hashes.end());
        size_t unique_count = std::distance(hashes.begin(), last);

        double coverage_pct = (static_cast<double>(unique_count) * 100.0) / total_attempts;

        // Для 32-битного хэша на 65792 входах по парадоксу дней рождения
        // ожидается ~0.5 коллизии, поэтому допускаем небольшой запас.
        // Для 64-битного хэша коллизии практически невозможны.
        const size_t allowed_collisions = (sizeof(HashT) == 4) ? 8 : 0;
        bool ok = (total_attempts - unique_count <= allowed_collisions);

        // Точный вывод: "100.00% (65792)"
        std::string actual_str = fixed2(coverage_pct) + "% (" +
                                 std::to_string(unique_count) + " unique)";
        std::string expected_str = (allowed_collisions > 0)
            ? ">= " + std::to_string(total_attempts - allowed_collisions) +
                  " unique (допуск " + std::to_string(allowed_collisions) + ")"
            : std::to_string(total_attempts);

        report(label, ok, expected_str, actual_str);
    }

    void run_period_check()
    {
        lfsr_hash::gens g;
        const auto &K1 = lfsr_hash::K1;
        const auto &K2 = lfsr_hash::K2;
        // Правый генератор имеет период T1 = p^(m-1) - 1 (малый период). У него есть "замороженные" состояния c*(K0, K0 + K1, K0 + K1 + K2, 1).
        // c - константа, [0, p-1].
        // Это так, потому что полином g(x) = (x - 1)v(x), где v(x) - полином (m-1)-степени с наибольшим периодом T1.
        // Полином (x-1) имеет длину цикла равную единице - он и порождает "замороженные" состояния.
        // У нас LFSR реализован в форме Галуа. Т.о., мы косвенно тестируем генератор на т.н. малый период.
        lfsr_hash::STATE lock_up_state1 = {0u, 0u, 0u, 0u, K2[4], (K2[4] + K2[5]) % 241u, (K2[4] + K2[5] + K2[6]) % 241u, 1u};
        g.g_241x4.set_state(lock_up_state1);
        g.g_241x4.next();
        bool ok1 = g.g_241x4.is_state_high(lock_up_state1);

        lfsr_hash::STATE lock_up_state2 = {0u, 0u, 0u, 0u, K1[4], (K1[4] + K1[5]) % 251u, (K1[4] + K1[5] + K1[6]) % 251u, 1u};
        g.g_251x4.set_state(lock_up_state2);
        g.g_251x4.next();
        bool ok2 = g.g_251x4.is_state_high(lock_up_state2);
        report("Period p^(m-1) test LFSR p = 241", ok1, state_to_string(lock_up_state1), state_to_string(g.g_241x4.get_state()));
        report("Period p^(m-1) test LFSR p = 251", ok2, state_to_string(lock_up_state2), state_to_string(g.g_251x4.get_state()));
    }

    void run_lfsr_benchmark()
    {
        hardcores::bind_to_core(1); // Стабилизация показаний.
        constexpr size_t N = 8 * 1024 * 1024;
        static std::vector<uint8_t> v(N, 0xAA);

        // Прогрев кэша.
        lfsr_hash::hash128(std::as_bytes(std::span(v)));

        timer_n::Timer timer;

        auto result = lfsr_hash::hash128(std::as_bytes(std::span(v)));
        hardcores::doNotOptimizeAway(result);
        const auto dt_ns = timer.elapsed_ns();

        double mb_s = (static_cast<double>(N) / (1024.0 * 1024.0)) / (dt_ns / 1e9);
        report("128-bit Performance", true, "", std::to_string((int)mb_s) + " MB/s");
    }

    void test_golden_hash()
    {
        std::array<uint8_t, GOLDEN_M> buff;
        for (size_t i = 0; i < GOLDEN_M; i++)
            buff[i] = static_cast<uint8_t>(i * 97 + 13);

        lfsr_hash::u128 hash = lfsr_hash::hash128(std::as_bytes(std::span(buff)));

        bool ok = (hash == GOLDEN_EXPECTED);
        auto to_str = [](const lfsr_hash::u128 &h)
        {
            return std::to_string(h.first) + ", " + std::to_string(h.second);
        };
        report("Golden Hash v5", ok, to_str(GOLDEN_EXPECTED), to_str(hash));
    }

    /**
     * @brief Предвычисленное стартовое состояние обязано совпадать
     * с единичным состоянием после соли S0.
     * @details `hasher::reset()` берёт готовый прототип вместо возведения
     * в степень; тест ловит расхождение, если константы или путь соли
     * поменяются, а прототип забудут пересчитать.
     */
    void test_start_prototype_matches_salt()
    {
        lfsr_hash::gens ref;
        ref.reset();
        ref.add_salt(lfsr_hash::S0);

        const auto &start = lfsr_hash::gens::start();
        const bool ok = (start.g_251x4.get_state() == ref.g_251x4.get_state()) &&
                        (start.g_241x4.get_state() == ref.g_241x4.get_state());
        report("Start prototype == unit + S0", ok, "equal", ok ? "equal" : "MISMATCH");
    }

    static std::string u128_str(const lfsr_hash::u128 &h)
    {
        return std::to_string(h.first) + ", " + std::to_string(h.second);
    }

    static std::array<uint8_t, 32> key_bytes_0_31()
    {
        std::array<uint8_t, 32> k{};
        for (int i = 0; i < 32; ++i)
            k[i] = static_cast<uint8_t>(i);
        return k;
    }

    /**
     * @brief KAT для keyed-режима (MAC).
     * @details Ключ + сообщение -> фиксированный тег. Любая правка схемы
     * (стартовое состояние, сид фолда, слова финализации, доменная метка)
     * обязана ломать эти векторы, иначе формат MAC меняется молча.
     */
    void test_mac_known_answer()
    {
        const auto k32 = key_bytes_0_31();
        const auto kc = lfsr_hash::make_key(std::as_bytes(std::span(k32)));
        const char abc[] = "abc";

        const lfsr_hash::u128 e1{3746917456379247612ull, 12925374993553030850ull};
        const auto h1 = lfsr_hash::mac128(kc, std::as_bytes(std::span(abc, 3)));
        report("MAC KAT: k32 + \"abc\"", h1 == e1, u128_str(e1), u128_str(h1));

        std::array<uint8_t, GOLDEN_M> g{};
        for (size_t i = 0; i < g.size(); ++i)
            g[i] = static_cast<uint8_t>(i * 97 + 13);
        const lfsr_hash::u128 e2{9392692468165270468ull, 17733873936044394212ull};
        const auto h2 = lfsr_hash::mac128(kc, std::as_bytes(std::span(g)));
        report("MAC KAT: k32 + 1037 B", h2 == e2, u128_str(e2), u128_str(h2));

        uint8_t k1[1] = {0x42};
        const auto kc1 = lfsr_hash::make_key(std::as_bytes(std::span(k1)));
        const lfsr_hash::u128 e3{3040855237601710559ull, 3809212307298759599ull};
        const auto h3 = lfsr_hash::mac128(kc1, std::as_bytes(std::span<const uint8_t>()));
        report("MAC KAT: k1 + empty", h3 == e3, u128_str(e3), u128_str(h3));
    }

    /**
     * @brief Один бит ключа меняет тег целиком, и MAC не равен unkeyed-хэшу.
     */
    void test_mac_key_avalanche()
    {
        auto k32 = key_bytes_0_31();
        const auto kc = lfsr_hash::make_key(std::as_bytes(std::span(k32)));
        auto k32b = k32;
        k32b[31] ^= 1;
        const auto kcb = lfsr_hash::make_key(std::as_bytes(std::span(k32b)));

        std::vector<uint8_t> msg(64, 0xA5);
        const auto h1 = lfsr_hash::mac128(kc, std::as_bytes(std::span(msg)));
        const auto h2 = lfsr_hash::mac128(kcb, std::as_bytes(std::span(msg)));
        const int d = static_cast<int>(std::popcount(h1.first ^ h2.first) +
                                       std::popcount(h1.second ^ h2.second));

        // Для 128-битного выхода ожидание 64 бита; границы 40..88 — это
        // примерно ±4 сигмы, то есть ловят «почти совпало», не флакая шум.
        report("MAC: 1-bit key change", h1 != h2 && d >= 40 && d <= 88, "40..88 bits",
               std::to_string(d) + " bits");

        const auto hu = lfsr_hash::hash128(std::as_bytes(std::span(msg)));
        report("MAC != unkeyed hash", h1 != hu, "different",
               h1 != hu ? "different" : "SAME");
    }

    /**
     * @brief Keyed-хэшер потоковый: результат не зависит от нарезки,
     * а reset() возвращает то же ключевое стартовое состояние.
     */
    void test_mac_streaming_matches_oneshot()
    {
        const auto k32 = key_bytes_0_31();
        const auto kc = lfsr_hash::make_key(std::as_bytes(std::span(k32)));

        std::array<uint8_t, 5000> buf{};
        for (size_t i = 0; i < buf.size(); ++i)
            buf[i] = static_cast<uint8_t>(i * 37 + 11);

        const auto one = lfsr_hash::mac128(kc, std::as_bytes(std::span(buf)));

        lfsr_hash::hasher h(kc);
        const size_t steps[] = {1, 7, 13, 64, 511, 512, 513, 1000};
        size_t p = 0;
        for (size_t s : steps)
        {
            const size_t take = (std::min)(s, buf.size() - p);
            h.update(std::as_bytes(std::span(buf.data() + p, take)));
            p += take;
        }
        h.update(std::as_bytes(std::span(buf.data() + p, buf.size() - p)));
        const auto chunked = h.finish();

        report("MAC: streaming == one-shot", chunked == one, u128_str(one), u128_str(chunked));

        // Тот же объект после reset() обязан дать тот же тег.
        h.reset();
        h.update(std::as_bytes(std::span(buf)));
        const auto again = h.finish();
        report("MAC: reset() keeps the key", again == one, u128_str(one), u128_str(again));
    }

    /**
     * @brief Допустимые длины ключа и отказ на границах.
     */
    void test_mac_key_lengths()
    {
        bool ok = true;
        std::string detail;

        for (size_t n : {1u, 16u, 32u, 64u})
        {
            std::array<uint8_t, lfsr_hash::KEY_MAX> k{};
            for (size_t i = 0; i < n; ++i)
                k[i] = static_cast<uint8_t>(i * 7 + 3);
            try
            {
                const auto kc = lfsr_hash::make_key(std::as_bytes(std::span(k.data(), n)));
                ok &= !(kc.start.s251 == lfsr_hash::STATE{});
            }
            catch (...)
            {
                ok = false;
                detail += "len " + std::to_string(n) + " threw; ";
            }
        }

        bool threw_empty = false, threw_long = false;
        try
        {
            lfsr_hash::make_key(std::span<const std::byte>());
        }
        catch (const std::invalid_argument &)
        {
            threw_empty = true;
        }
        std::array<uint8_t, lfsr_hash::KEY_MAX + 1> too_long{};
        try
        {
            lfsr_hash::make_key(std::as_bytes(std::span(too_long)));
        }
        catch (const std::invalid_argument &)
        {
            threw_long = true;
        }

        ok = ok && threw_empty && threw_long;
        if (!ok)
            detail += std::string(threw_empty ? "" : "empty accepted; ") +
                      (threw_long ? "" : "65 B accepted; ");
        report("MAC: key length 1..64", ok, "1..64 ok, 0/65 rejected",
               ok ? "1..64 ok, 0/65 rejected" : detail);
    }

    /**
     * @brief Длина ключа входит в доменную метку: "a" и "a\0" — разные ключи.
     * @details Ключ дополняется нулями до 64 байт (как в HMAC), поэтому без
     * длины в метке эти два ключа были бы неразличимы.
     */
    void test_mac_key_length_binding()
    {
        const uint8_t a1[2] = {'a', 0};
        const auto k1 = lfsr_hash::make_key(std::as_bytes(std::span(a1, 1)));
        const auto k2 = lfsr_hash::make_key(std::as_bytes(std::span(a1, 2)));

        const uint8_t msg[] = {'m', 's', 'g'};
        const auto h1 = lfsr_hash::mac128(k1, std::as_bytes(std::span(msg)));
        const auto h2 = lfsr_hash::mac128(k2, std::as_bytes(std::span(msg)));

        report("MAC: key \"a\" != key \"a\\0\"", h1 != h2, "different",
               h1 != h2 ? "different" : "SAME");
    }

    /**
     * @brief Показатели солей обязаны быть взаимно просты с порядком группы,
     * на которой действует возведение в степень.
     * @details Младшие регистры — поле GF(p^4), порядок p^4 - 1. Старшие —
     * алгебра GF(p) x GF(p^3), порядок обратимых элементов (p - 1)(p^3 - 1):
     * с периодом p^3 - 1 он совпадает по взаимной простоте только потому, что
     * p - 1 делит p^3 - 1. Проверяем оба множителя и саму делимость.
     */
    void test_salt_injectivity()
    {
        const lfsr_hash::salt salts[] = {lfsr_hash::S0, lfsr_hash::S1,
                                         lfsr_hash::S2};
        bool ok = true;
        for (const auto &s : salts)
        {
            const auto e = static_cast<uint64_t>(s.q);
            ok &= lfsr_hash::salt_is_injective(s.q);
            ok &= std::gcd(e, lfsr_hash::T_251_4) == 1;
            ok &= std::gcd(e, lfsr_hash::T_241_4) == 1;
            ok &= std::gcd(e, lfsr_hash::U_251) == 1;
            ok &= std::gcd(e, lfsr_hash::U_241) == 1;
        }

        // Именно это свойство позволяло проверять только период — пусть тест
        // падает, если оно когда-нибудь перестанет выполняться.
        ok &= (lfsr_hash::T_251_3 % (lfsr_hash::P_251 - 1)) == 0;
        ok &= (lfsr_hash::T_241_3 % (lfsr_hash::P_241 - 1)) == 0;

        // Плохие показатели обязаны отвергаться: 0 — «без сдвига», 5 делит
        // порядки всех четырёх групп, 6 — все, кроме кубического 251-го,
        // 7 — только поле 251^4. Инъективность нужна на всех сразу.
        ok &= !lfsr_hash::salt_is_injective(0);
        ok &= !lfsr_hash::salt_is_injective(5);
        ok &= !lfsr_hash::salt_is_injective(6);
        ok &= !lfsr_hash::salt_is_injective(7);

        report("Salt exponents coprime with group orders", ok, "injective",
               ok ? "injective" : "NOT INJECTIVE");
    }

    /**
     * @brief Перекрёстная связь полос нелинейного фолда.
     * @details Различие в первом 32-байтном блоке (полоса 0) после полного
     * 512-байтного цикла (16 блоков, четыре прохода по полосам) обязано дойти
     * до всех четырёх полос: иначе след остаётся в одной цепочке.
     */
    void test_fold_lane_mixing()
    {
        std::array<uint8_t, 512> a;
        for (size_t i = 0; i < a.size(); ++i)
            a[i] = static_cast<uint8_t>(i * 31 + 7);
        auto b = a;
        b[0] ^= 1;

        lfsr_hash::fold_acc fa, fb;
        fa.reset();
        fb.reset();
        fa.update(a.data(), a.size());
        fb.update(b.data(), b.size());
        fa.flush();
        fb.flush();

        int diff = 0;
        for (int i = 0; i < 4; ++i)
        {
            lfsr8::u32 x[8], y[8];
            lfsr_hash::fold_store(fa.lane(i), x);
            lfsr_hash::fold_store(fb.lane(i), y);
            bool d = false;
            for (int j = 0; j < 8; ++j)
                d |= (x[j] != y[j]);
            diff += d ? 1 : 0;
        }
        report("Fold: cross-lane mixing", diff == 4, "4/4 lanes differ",
               std::to_string(diff) + "/4 lanes differ");
    }

    /**
     * @brief Выход фолда обязан иметь ранг 128, а не 120.
     * @details Старая упаковка (w << 7) ^ (w >> 9) дублировала один бит
     * в каждом байте и не использовала часть битов w, поэтому на слово
     * приходилось 15 независимых бит. Проверяем ранг матрицы u32 -> 16 бит
     * над GF(2) для каждого из восьми слов.
     */
    void test_fold_output_rank()
    {
        bool ok = true;
        int total_rank = 0;
        for (int j = 0; j < 8; ++j)
        {
            uint32_t pivot[16] = {};
            int rank = 0;
            for (int b = 0; b < 32; ++b)
            {
                uint32_t w[8] = {};
                w[j] = static_cast<uint32_t>(1u) << b;
                uint8_t out[16] = {};
                lfsr_hash::fold_pack(w, out);
                uint32_t row = static_cast<uint32_t>(out[2 * j]) |
                               (static_cast<uint32_t>(out[2 * j + 1]) << 8);
                for (int bit = 15; bit >= 0 && row != 0; --bit)
                {
                    if ((row & (static_cast<uint32_t>(1u) << bit)) == 0)
                        continue;
                    if (pivot[bit] != 0)
                    {
                        row ^= pivot[bit];
                    }
                    else
                    {
                        pivot[bit] = row;
                        ++rank;
                        break;
                    }
                }
            }
            total_rank += rank;
            if (rank != 16)
                ok = false;
        }
        report("Fold output has full 128-bit rank", ok, "rank 128",
               "rank " + std::to_string(total_rank));
    }

    /**
     * @brief Регрессия на линейную инъекцию.
     * @details Без нелинейного слоя состояние зависело бы только от word mod p, поэтому правка
     * одного 16-битного слова на lcm(251,241) = 60491 не меняла хэш вообще
     * (бесплатная коллизия). В v5 нелинейный фолд обязан это поймать.
     */
    void test_linear_injection_attack()
    {
        constexpr uint32_t D = 251u * 241u; // 60491
        constexpr size_t N = 4096;

        auto make = [](std::array<uint8_t, N> &x, size_t off, uint32_t word)
        {
            for (size_t i = 0; i < N; ++i)
                x[i] = static_cast<uint8_t>(i * 37 + 11);
            x[off] = static_cast<uint8_t>(word & 0xFF);
            x[off + 1] = static_cast<uint8_t>(word >> 8);
        };

        bool ok = true;
        for (size_t off : {size_t(2), size_t(1000), size_t(2000), size_t(4094)})
        {
            std::array<uint8_t, N> a, b;
            make(a, off, 16);
            make(b, off, 16 + D);
            ok &= (lfsr_hash::hash128(std::as_bytes(std::span(a))) !=
                   lfsr_hash::hash128(std::as_bytes(std::span(b))));
        }
        report("v5: linear injection attack is detected", ok,
               "different hashes", ok ? "different hashes" : "COLLISION");
    }

    /// Потоковый режим обязан совпадать с одноразовым при любом размере кусков.
    void test_streaming_consistency()
    {
        constexpr size_t N = 100 * 1024 + 7;
        std::vector<uint8_t> data(N);
        for (size_t i = 0; i < N; ++i)
            data[i] = static_cast<uint8_t>(i * 131 + 7);

        const auto one = lfsr_hash::hash128(std::as_bytes(std::span(data)));

        bool ok = true;
        for (size_t chunk : {size_t(1), size_t(7), size_t(32), size_t(511),
                             size_t(512), size_t(513), size_t(4096), size_t(65536)})
        {
            lfsr_hash::hasher h;
            for (size_t i = 0; i < N; i += chunk)
            {
                const size_t take = (std::min)(chunk, N - i);
                h.update(std::as_bytes(std::span(data.data() + i, take)));
            }
            if (h.finish() != one)
                ok = false;
        }
        report("v5: streaming == one-shot", ok, "equal", ok ? "equal" : "MISMATCH");
    }


    /**
     * @brief Регрессия: соль с q = 0 не должна стирать состояние.
     * @details Возведение в степень с нулём — тождество, а не x^0 = 1:
     * состояние не должно схлопываться в единичное.
     */
    void test_zero_salt_does_not_reset()
    {
        lfsr_hash::gens g;
        g.reset();

        // Уводим состояние от единичного.
        std::array<std::byte, 64> data{};
        ingest_fast(g, std::span<const std::byte>(data));

        const auto s251_before = g.g_251x4.get_state();
        const auto s241_before = g.g_241x4.get_state();

        g.g_251x4.power_by(0);
        g.g_241x4.power_by(0);
        const bool power_ok = (g.g_251x4.get_state() == s251_before) &&
                              (g.g_241x4.get_state() == s241_before);

        // Соль с q = 0: шаг с входом применяется, но состояние не обнуляется.
        g.add_salt({0, 2, 3});
        static constexpr lfsr_hash::STATE unit = {1, 0, 0, 0, 1, 0, 0, 0};
        const bool salt_ok = (g.g_251x4.get_state() != unit) &&
                             (g.g_241x4.get_state() != unit);

        bool negative_salt_rejected = false;
        try
        {
            g.add_salt({-1, 2, 3});
        }
        catch (const std::invalid_argument &)
        {
            negative_salt_rejected = true;
        }
        const bool all_ok = power_ok && salt_ok && negative_salt_rejected;
        report("v5: zero/negative salt handling", all_ok,
               "state preserved, negative rejected",
               all_ok ? "ok" : "BROKEN");
    }

    /// Длина должна связываться полностью, а не только через чётность.
    void test_length_binding()
    {
        std::vector<uint8_t> a(64, 0x41), b(65, 0x41), zero(1, 0x00);
        const bool ok =
            lfsr_hash::hash128(std::as_bytes(std::span(a))) !=
                lfsr_hash::hash128(std::as_bytes(std::span(b))) &&
            lfsr_hash::hash128(std::span<const std::byte>{}) !=
                lfsr_hash::hash128(std::as_bytes(std::span(zero)));
        report("v5: full length is bound", ok, "different", ok ? "different" : "SAME");
    }

    /**
     * @brief Регрессия: `LFSR::next()` обязан приводить вход по модулю p.
     * @details SIMD-путь складывает 16-битные ячейки, поэтому сырой вход,
     * близкий к 2^16, раньше переполнял сумму и расходился со скалярной
     * моделью; из-за этого next()/back() переставали быть обратными.
     * Тест сверяет next() со scalar_next() и проверяет round-trip на граничных
     * значениях, включая 65535 (максимум SAMPLE для m > 4).
     */
    void test_lfsr_next_back_boundary_inputs()
    {
        const lfsr8::u16 inputs[] = {0, 1, 250, 251, 1020, 2000, 60000, 65535};

        lfsr8::u16x8 K{};
        K[0] = 250; K[1] = 2; K[2] = 2; K[3] = 1;
        K[4] = 5;   K[5] = 7; K[6] = 11; K[7] = 13;

        lfsr8::u16x8 st{};
        st[0] = 1; st[4] = 1; st[7] = 250;

        bool eq = true;
        bool inverse = true;
        for (const auto in : inputs)
        {
            lfsr8::LFSR<251, 8> g{K};
            g.set_state(st);
            g.next(in);

            lfsr8::u16x8 ref = st;
            lfsr8::scalar_next<251, 8>(ref, K, in);
            eq &= (g.get_state() == ref);

            g.back(in);
            inverse &= (g.get_state() == st);
        }

        // Ветка m <= 4 (32-битные ячейки, скалярный путь) — тот же контракт.
        lfsr8::u32x4 K32{250, 2, 2, 1};
        lfsr8::u32x4 st32{1, 2, 3, 4};
        lfsr8::LFSR<251, 4> g32{K32};
        g32.set_state(st32);
        g32.next(70000);
        lfsr8::u32x4 ref32 = st32;
        lfsr8::scalar_next<251, 4>(ref32, K32, 70000);
        eq &= (g32.get_state() == ref32);

        report("LFSR::next == scalar_next (boundary inputs)", eq,
               "equal", eq ? "equal" : "MISMATCH");
        report("LFSR::next/back round-trip (boundary inputs)", inverse,
               "identity", inverse ? "identity" : "BROKEN");
    }

    /**
     * @brief Регрессия: `set_K()` обязан пересчитать матрицы блочного движка.
     * @details Матрицы строятся по K, поэтому next_simd_block() после set_K()
     * должен совпадать с 4 тактами next_simd() по новым коэффициентам,
     * а состояние — не сбрасываться.
     */
    void test_set_K_rebuilds_matrices()
    {
        const lfsr8::u16x8 K1 = lfsr_hash::K1;                  // штатные
        const lfsr8::u16x8 K2{7, 0, 4, 3, 1, 2, 3, 4};          // подменённые

        const lfsr8::u16x8 st{1, 2, 3, 4, 5, 6, 7, 8};

        alignas(16) uint8_t raw[16];
        for (int i = 0; i < 16; ++i)
            raw[i] = static_cast<uint8_t>(i * 7 + 3);
        const lfsr8::block128 blk = lfsr8::load_block128(raw);

        // Блочный путь по матрицам.
        lfsr8::LFSR_paired_2x4<251> block_engine{K1};
        block_engine.set_K(K2);
        block_engine.set_state(st);
        block_engine.next_simd_block(blk);
        const auto block_state = block_engine.get_state();

        // Скалярный путь: 4 потактовых шага теми же входами.
        lfsr8::LFSR_paired_2x4<251> step_engine{K1};
        step_engine.set_K(K2);
        step_engine.set_state(st);
        for (int s = 0; s < 4; ++s)
        {
            const uint16_t lo = static_cast<uint16_t>(raw[2 * s] | (raw[2 * s + 1] << 8));
            const uint16_t hi = static_cast<uint16_t>(raw[8 + 2 * s] | (raw[9 + 2 * s] << 8));
            step_engine.next_simd(lo, hi);
        }

        const bool forward_ok = (block_state == step_engine.get_state());

        // Обратный блочный шаг обязан вернуть исходное состояние.
        block_engine.back_simd_block(blk);
        const bool back_ok = (block_engine.get_state() == st);

        report("set_K rebuilds block matrices", forward_ok,
               "block == 4 steps", forward_ok ? "equal" : "STALE MATRICES");
        report("back_simd_block inverts next_simd_block after set_K", back_ok,
               "identity", back_ok ? "identity" : "BROKEN");
    }

    /**
     * @brief Нулевой коэффициент при x^0 не должен вешать программу.
     * @details В Release без assert поиск обратного коэффициента зацикливался;
     * теперь конструктор и set_K() бросают std::invalid_argument.
     */
    void test_zero_coefficient_rejected()
    {
        bool single = false;
        bool paired = false;
        bool set_k = false;

        try
        {
            lfsr8::LFSR<251, 8> g{lfsr8::u16x8{0, 1, 1, 1, 1, 1, 1, 1}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            single = true;
        }

        try
        {
            lfsr8::LFSR_paired_2x4<251> g{lfsr8::u16x8{1, 1, 1, 1, 0, 1, 1, 1}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            paired = true;
        }

        try
        {
            lfsr8::LFSR_paired_2x4<251> g{lfsr_hash::K1};
            g.set_K(lfsr8::u16x8{0, 1, 1, 1, 1, 1, 1, 1});
        }
        catch (const std::invalid_argument &)
        {
            set_k = true;
        }

        const bool ok = single && paired && set_k;
        report("zero K[0] rejected (ctor/set_K)", ok, "exceptions",
               ok ? "exceptions" : "NOT REJECTED");

        // Коэффициенты вне GF(p) должны отвергаться: иначе SIMD-умножение
        // 16-битных ячеек переполняется и математика молча искажается.
        bool over_single = false;
        bool over_paired = false;
        bool over_wide = false;

        try
        {
            lfsr8::LFSR<251, 8> g{lfsr8::u16x8{1, 251, 1, 1, 1, 1, 1, 1}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            over_single = true;
        }

        try
        {
            lfsr8::LFSR_paired_2x4<251> g{lfsr8::u16x8{1, 1, 300, 1, 1, 1, 1, 1}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            over_paired = true;
        }

        // Ветка m <= 4 использует 32-битные ячейки — проверяем и её.
        try
        {
            lfsr8::LFSR<65521, 4> g{lfsr8::u32x4{1, 70000, 1, 1}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            over_wide = true;
        }

        const bool range_ok = over_single && over_paired && over_wide;
        report("K coefficients outside GF(p) rejected", range_ok, "exceptions",
               range_ok ? "exceptions" : "NOT REJECTED");
    }

    /**
     * @brief Необратимый коэффициент при составном p не должен вешать процесс.
     * @details При p = 6 коэффициент 2 ненулевой, но gcd(2, 6) != 1; старый
     * поиск обратного перебором зацикливался. Конструктор и set_K() обязаны
     * бросать std::invalid_argument.
     */
    void test_non_coprime_coefficient_rejected()
    {
        bool single = false;
        bool paired = false;
        bool set_k_single = false;
        bool set_k_paired = false;

        try
        {
            lfsr8::LFSR<6, 1> g{lfsr8::u32x4{2, 0, 0, 0}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            single = true;
        }
        try
        {
            lfsr8::LFSR_paired_2x4<6> g{lfsr8::u16x8{2, 0, 0, 0, 1, 0, 0, 0}};
            (void)g;
        }
        catch (const std::invalid_argument &)
        {
            paired = true;
        }
        try
        {
            lfsr8::LFSR<6, 1> g{lfsr8::u32x4{1, 0, 0, 0}};
            g.set_K(lfsr8::u32x4{2, 0, 0, 0});
        }
        catch (const std::invalid_argument &)
        {
            set_k_single = true;
        }
        try
        {
            lfsr8::LFSR_paired_2x4<6> g{lfsr8::u16x8{1, 0, 0, 0, 1, 0, 0, 0}};
            g.set_K(lfsr8::u16x8{1, 0, 0, 0, 2, 0, 0, 0});
        }
        catch (const std::invalid_argument &)
        {
            set_k_paired = true;
        }

        const bool ok = single && paired && set_k_single && set_k_paired;
        report("non-coprime K[0]/K[4] rejected (composite p)", ok, "exceptions",
               ok ? "exceptions" : "NOT REJECTED");
    }

    /**
     * @brief Защита контракта hasher: set_key() — только до данных,
     * finish() — один раз на сообщение.
     */
    void test_hasher_guards()
    {
        std::array<uint8_t, 32> raw{};
        for (size_t i = 0; i < raw.size(); ++i)
            raw[i] = static_cast<uint8_t>(i * 11 + 1);
        const auto kc = lfsr_hash::make_key(std::as_bytes(std::span(raw)));

        bool set_key_after_data = false;
        bool finish_twice = false;
        bool update_after_finish = false;

        {
            lfsr_hash::hasher h;
            const std::array<std::byte, 4> data{};
            h.update(std::span<const std::byte>(data));
            try
            {
                h.set_key(kc);
            }
            catch (const std::logic_error &)
            {
                set_key_after_data = true;
            }
        }
        {
            lfsr_hash::hasher h;
            h.finish();
            try
            {
                h.update(std::span<const std::byte>());
            }
            catch (const std::logic_error &)
            {
                update_after_finish = true;
            }
            try
            {
                h.finish();
            }
            catch (const std::logic_error &)
            {
                finish_twice = true;
            }
        }

        const bool ok = set_key_after_data && finish_twice && update_after_finish;
        report("hasher guards (set_key/finish/update)", ok, "logic_error",
               ok ? "logic_error" : "NOT THROWN");
    }

    /**
     * @brief set_state() обязан нормализовать ячейки по модулю p:
     * иначе SIMD-умножение 16-битных ячеек переполняется и расходится
     * со скалярным next()/back().
     */
    void test_set_state_normalization()
    {
        lfsr_hash::gens g_simd, g_scalar;
        g_simd.g_251x4.set_state({1, 0, 0, 300, 1, 0, 0, 400});
        g_scalar.g_251x4.set_state({1, 0, 0, 300, 1, 0, 0, 400});

        g_simd.g_251x4.next_simd(17, 29);
        g_scalar.g_251x4.next(17, 29);
        const bool state_ok = (g_simd.g_251x4.get_state() == g_scalar.g_251x4.get_state());

        lfsr8::LFSR<251, 8> single{lfsr_hash::K1};
        const lfsr8::u16x8 raw{1, 2, 3, 4, 5, 6, 7, 60000};
        single.set_state(raw);
        lfsr8::u16x8 expected{};
        for (int i = 0; i < 8; ++i)
            expected[i] = static_cast<uint16_t>(raw[i] % 251u);
        lfsr8::scalar_next<251, 8>(expected, lfsr_hash::K1, static_cast<uint16_t>(65535));
        single.next(65535);
        const bool single_ok = (single.get_state() == expected);

        report("set_state normalizes cells mod p", state_ok && single_ok,
               "normalized", (state_ok && single_ok) ? "normalized" : "MISMATCH");
    }

    /**
     * @brief Парсинг строк файла контрольных сумм.
     * @details Мусорный hex должен отвергаться целиком, а не разбираться
     * частично (std::from_chars возвращает errc{} и на префиксе).
     */
    void test_hash_list_parsing()
    {
        using namespace lfsr_file_hash;

        bool ok = true;

        const auto good = parse_versioned_hash("$lfsr128$v5$00112233445566778899aabbccddeeff");
        ok &= good.is_valid;
        ok &= (good.version == HASH_VERSION_PREFIX);

        const auto h = hex_to_u128(good.hex_hash);
        ok &= h.has_value();
        if (h)
            ok &= (h->first == 0x0011223344556677ull) && (h->second == 0x8899aabbccddeeffull);

        // Мусор в конце, в середине и неверная длина.
        ok &= !hex_to_u128("00112233445566778899aabbccddeefz");
        ok &= !hex_to_u128("0011223g445566778899aabbccddeeff");
        ok &= !hex_to_u128("0011");
        ok &= !hex_to_u128("00112233445566778899aabbccddeeff0");

        // Legacy-строка без префикса и неподдерживаемая версия.
        const auto legacy = parse_versioned_hash("00112233445566778899aabbccddeeff");
        ok &= (legacy.version == "legacy") && legacy.is_valid;
        const auto old_version = parse_versioned_hash("$lfsr128$v4$00112233445566778899aabbccddeeff");
        ok &= (old_version.version != HASH_VERSION_PREFIX);

        // Экранирование имён с \, LF и CR обязано быть обратимым.
        const std::string_view tricky = "dir\\name\nline\r.txt";
        ok &= filename_needs_escape(tricky);
        const std::string escaped = escape_filename(tricky);
        ok &= (escaped == "dir\\\\name\\nline\\r.txt");
        const auto unescaped = unescape_filename(escaped);
        ok &= unescaped.has_value() && (*unescaped == tricky);
        ok &= !unescape_filename("bad\\");
        ok &= !unescape_filename("bad\\x");
        ok &= !filename_needs_escape("plain.txt");

        report("hash list parsing (valid/garbage/legacy/escaping)", ok,
               "all cases handled", ok ? "all cases handled" : "WRONG");
    }

    /**
     * @brief Файловый конвейер обязан давать тот же хэш, что и буфер в памяти.
     * @details Покрывает двойную буферизацию (вход длиннее CHUNK_SIZE),
     * неполный последний буфер и пустой файл.
     */
    void test_file_hash_pipeline()
    {
        namespace fs = std::filesystem;

        bool ok = false;
        std::string detail = "not run";
        fs::path full_path;
        fs::path empty_path;

        try
        {
            // Уникальный суффикс: два одновременно запущенных --test (например,
            // из cli_test.sh и вручную) не должны делить один временный файл.
            const std::string unique = std::to_string(std::random_device{}());
            const fs::path dir = fs::temp_directory_path();
            full_path = dir / ("lfsr128sum_selftest_full_" + unique + ".bin");
            empty_path = dir / ("lfsr128sum_selftest_empty_" + unique + ".bin");

            std::vector<uint8_t> data(lfsr_file_hash::CHUNK_SIZE + 12345);
            for (size_t i = 0; i < data.size(); ++i)
                data[i] = static_cast<uint8_t>(i * 131 + 17);

            {
                std::ofstream f(full_path, std::ios::binary);
                f.write(reinterpret_cast<const char *>(data.data()),
                        static_cast<std::streamsize>(data.size()));
                if (!f)
                    throw std::runtime_error("не удалось записать тестовый файл");
            }
            {
                std::ofstream f(empty_path, std::ios::binary);
                if (!f)
                    throw std::runtime_error("не удалось создать пустой тестовый файл");
            }

            ProgressBar bar(0, "selftest"); // total = 0: бар ничего не печатает
            const auto file_hash = lfsr_file_hash::calculate_file_hash128(full_path, bar, 0);
            const auto mem_hash = lfsr_hash::hash128(std::as_bytes(std::span(data)));

            const auto empty_file_hash = lfsr_file_hash::calculate_file_hash128(empty_path, bar, 0);
            const auto empty_mem_hash = lfsr_hash::hash128(std::span<const std::byte>{});

            const bool full_ok = (file_hash == mem_hash);
            const bool empty_ok = (empty_file_hash == empty_mem_hash);
            ok = full_ok && empty_ok;
            detail = ok ? "equal" : (full_ok ? "empty MISMATCH" : "full MISMATCH");
        }
        catch (const std::exception &e)
        {
            detail = e.what();
        }

        std::error_code ec;
        fs::remove(full_path, ec);
        fs::remove(empty_path, ec);

        report("file pipeline == one-shot hash", ok, "equal", detail);
    }

    /**
     * @brief Исключение из прогресс-бара в потоке consumer не должно
     * приводить к std::terminate: оно обязано дойти до вызывающего кода,
     * а производитель — не зависнуть в ожидании буфера.
     */
    void test_file_pipeline_exception_propagation()
    {
        namespace fs = std::filesystem;

        struct throwing_bar : ProgressBar
        {
            using ProgressBar::ProgressBar;
            void update(uint64_t) override { throw std::runtime_error("bar failure"); }
        };

        bool ok = false;
        std::string detail = "not run";
        const fs::path path = fs::temp_directory_path() /
                              ("lfsr128sum_selftest_throw_" +
                               std::to_string(std::random_device{}()) + ".bin");

        try
        {
            {
                std::ofstream f(path, std::ios::binary);
                const std::vector<char> data(lfsr_file_hash::CHUNK_SIZE + 1, 'x');
                f.write(data.data(), static_cast<std::streamsize>(data.size()));
                if (!f)
                    throw std::runtime_error("не удалось записать тестовый файл");
            }

            throwing_bar bar(0, "selftest");
            try
            {
                (void)lfsr_file_hash::calculate_file_hash128(path, bar, 0);
                detail = "no exception";
            }
            catch (const std::runtime_error &e)
            {
                ok = (std::string_view(e.what()) == "bar failure");
                detail = ok ? "propagated" : "wrong exception";
            }
        }
        catch (const std::exception &e)
        {
            detail = e.what();
        }

        std::error_code ec;
        fs::remove(path, ec);

        report("file pipeline propagates consumer exceptions", ok, "propagated", detail);
    }

    /**
     * @brief Недостаточный буфер в io_utils должен бросать исключение,
     * а не молча оставлять приёмник без изменений.
     */
    void test_io_utils_bounds()
    {
        io_u::io_utils io;
        // Не называем буфер small: в Windows SDK (rpcndr.h) это макрос.
        std::array<uint8_t, 2> tiny_buf{};
        uint32_t value = 0;

        bool write_threw = false;
        bool read_threw = false;
        try
        {
            io.copy_to_mem<uint32_t>(0x11223344u, tiny_buf);
        }
        catch (const std::out_of_range &)
        {
            write_threw = true;
        }
        try
        {
            io.read_mem(value, tiny_buf);
        }
        catch (const std::out_of_range &)
        {
            read_threw = true;
        }

        const bool ok = write_threw && read_threw && value == 0;
        report("io_utils rejects undersized buffers", ok, "throws",
               ok ? "throws" : "SILENT");
    }
};
