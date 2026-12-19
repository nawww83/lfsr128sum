#pragma once
#include <iostream>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>
#include <sstream>

#ifdef _WIN32
#include <windows.h>
#ifndef ENABLE_VIRTUAL_TERMINAL_PROCESSING
#define ENABLE_VIRTUAL_TERMINAL_PROCESSING 0x0004
#endif
#endif

class ProgressBar {
private:
    // Именно uint64_t, а не size_t: размер файла/пачки приходит из fs::file_size
    // и на 32-битных сборках не должен обрезаться до 4 ГБ.
    uint64_t total_size;
    std::string label;
    int last_pct;
    std::chrono::steady_clock::time_point start_time;
    std::chrono::steady_clock::time_point last_render_time;
    double smoothed_speed = 0; // Для плавности
    const double alpha = 0.1;   // Коэффициент сглаживания (0.1 - очень плавно, 0.5 - быстро)

public:
    virtual ~ProgressBar() = default;

    ProgressBar(uint64_t total, std::string label )
        : total_size(total), label(label), last_pct(-1) {
        
        #ifdef _WIN32
        // Активируем цвета для Windows
        HANDLE hOut = GetStdHandle(STD_ERROR_HANDLE);
        DWORD dwMode = 0;
        if (hOut != INVALID_HANDLE_VALUE && GetConsoleMode(hOut, &dwMode)) {
            SetConsoleMode(hOut, dwMode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
        }
        #endif
        
        start_time = std::chrono::steady_clock::now();
        last_render_time = start_time;
    }

    void set_label(const std::string& new_label) {
        label = new_label;
        last_pct = -1; // Принудительно вызываем перерисовку при смене файла
    }

    // virtual — чтобы тест мог подменить бар и проверить проброс исключений
    // из потока-потребителя (иначе std::thread уронил бы процесс).
    virtual void update(uint64_t processed) {
        if (total_size == 0) return;
        // Считаем в double и ограничиваем 0..100: целочисленное processed*100
        // переполнялось бы на файлах > 1.8e17 байт, а при росте файла процент
        // уходил бы за 100.
        double pct_d = (static_cast<double>(processed) * 100.0) /
                       static_cast<double>(total_size);
        if (pct_d < 0.0) pct_d = 0.0;
        if (pct_d > 100.0) pct_d = 100.0;
        int pct = static_cast<int>(pct_d);

        const auto now = std::chrono::steady_clock::now();
        const double elapsed = std::chrono::duration<double>(now - start_time).count();
        const double since_render = std::chrono::duration<double>(now - last_render_time).count();

        // Перерисовываем не только при смене процента: иначе после достижения
        // 100 % (например, файл вырос во время хэширования) скорость и ETA
        // навсегда замирали бы. Раз в 0.1 с обновляем показатели принудительно.
        if (pct == last_pct && since_render < 0.1) return;

        // Пропускаем самый первый мизерный шаг времени, чтобы избежать деления на микросекунды
        if (elapsed < 0.05) return;

        // Текущая средняя скорость
        double current_speed = (elapsed > 0) ? (processed / elapsed) : 0;

        if (smoothed_speed == 0) {
            // Инициализируем более адекватным значением текущей средней скорости
            smoothed_speed = current_speed;
        } else {
            // Если шаг по времени нормальный, сглаживаем как обычно
            smoothed_speed = (alpha * current_speed) + (1.0 - alpha) * smoothed_speed;
        }

        const double remaining = (processed < total_size)
            ? static_cast<double>(total_size - processed)
            : 0.0;
        double eta = (smoothed_speed > 0) ? (remaining / smoothed_speed) : 0;
        const double max_eta = static_cast<double>((std::numeric_limits<int>::max)());
        if (!(eta >= 0.0))
            eta = 0.0; // защита от отрицательного/NaN
        if (eta > max_eta)
            eta = max_eta; // static_cast<int> вне диапазона — UB

        // Собираем всё в одну строку-буфер
        std::stringstream ss;
        ss << "\r\033[K" << label << ": [";
        
        int barWidth = 25;
        int pos = (barWidth * pct) / 100;

        ss << "\033[32m"; // Green
        for (int i = 0; i < barWidth; ++i) {
            if (i < pos) ss << "█";
            else if (i == pos) ss << "▓";
            else ss << "░";
        }
        ss << "\033[0m " << pct << "% ";

        ss << "\033[36m| " << std::fixed << std::setprecision(1) 
           << (smoothed_speed / 1024 / 1024) << " MB/s "
           << "| ETA: " << static_cast<int>(eta) << "s\033[0m";

        // Однократный вывод всей строки убирает фликкер
        std::string output = ss.str();
        std::cerr.write(output.c_str(), output.size());
        std::cerr.flush();

        last_pct = pct;
        last_render_time = now;
    }
    void finish() {
        std::cerr << std::endl;
    }
};
