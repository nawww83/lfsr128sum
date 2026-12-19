#pragma once

#include <cstdint>
#include <cstring>
#include <span>
#include <bit>
#include <concepts>
#include <stdexcept>
#include <type_traits>

namespace io_u
{
    /**
     * @brief Утилиты для безопасного чтения и записи примитивных типов в байтовые буферы.
     * Поддерживает автоматическую обработку порядка байт (Endianness) и любые контейнеры.
     */
    struct io_utils
    {
        /**
         * @brief Записывает целое число в буфер.
         * При необходимости меняет порядок байт на Little Endian (стандарт для большинства протоколов).
         *
         * @tparam T Тип записываемого числа (uint16_t, uint32_t и т.д.).
         * @tparam B Тип байта в буфере (uint8_t, std::byte, char).
         * @tparam Extent Размер спана (автоматически выводится для массивов и векторов).
         *
         * @param x Значение для записи.
         * @param buffer Спан, в который производится запись.
         */
        template <std::integral T, typename B, std::size_t Extent>
            requires(sizeof(B) == 1)
        inline void copy_to_mem(T x, std::span<B, Extent> buffer)
        {
            // Молчаливый no-op скрывал бы ошибку размера у вызывающего кода.
            if (buffer.size() < sizeof(T))
                throw std::out_of_range("io_utils: буфер меньше записываемого типа");

            // В C++20 проверка порядка байт выполняется на этапе компиляции
            if constexpr (std::endian::native == std::endian::big)
            {
                x = swap_bytes(x);
            }
            std::memcpy(buffer.data(), &x, sizeof(T));
        }

        /**
         * @brief Читает целое число из буфера.
         * Автоматически корректирует порядок байт, если нативная архитектура — Big Endian.
         *
         * @param x Ссылка на переменную, в которую будет записан результат.
         * @param buffer Спан с исходными данными (может быть константным).
         */
        template <std::integral T, typename B, std::size_t Extent>
            requires(sizeof(B) == 1)
        inline void read_mem(T &x, std::span<const B, Extent> buffer)
        {
            // Молчаливый no-op оставлял бы x без изменений и скрывал ошибку.
            if (buffer.size() < sizeof(T))
                throw std::out_of_range("io_utils: буфер меньше читаемого типа");

            std::memcpy(&x, buffer.data(), sizeof(T));
            if constexpr (std::endian::native == std::endian::big)
            {
                x = swap_bytes(x);
            }
        }

        /**
         * @brief Вспомогательная перегрузка для удобного вызова с контейнерами (массивы, векторы).
         */
        template <std::integral T, typename Container>
        inline void copy_to_mem(T x, Container &c)
        {
            copy_to_mem(x, std::span{c});
        }

        template <std::integral T, typename Container>
        inline void read_mem(T &x, const Container &c)
        {
            read_mem(x, std::span{c});
        }

    private:
        /**
         * @brief Реверс байтов для целых чисел. Аналог std::byteswap из C++23.
         */
        template <std::integral T>
        inline constexpr T swap_bytes(T val) noexcept
        {
            using U = std::make_unsigned_t<T>;
            U u = static_cast<U>(val);
            U res{};
            for (std::size_t i = 0; i < sizeof(U); ++i)
            {
                res = static_cast<U>((res << 8) | (u & 0xFF));
                u >>= 8;
            }
            return static_cast<T>(res);
        }
    };

} // namespace io_u
