#include "BriansGrayanotoxins/ToxinModel.hpp"
#include <iostream>
#include <iomanip>

int main() {
    brians_grayanotoxins::ToxinDatabase db;

    std::cout << "=== BriansGrayanotoxins v0.1.0: Nav Channel Kinetic Simulator ===\n\n";
    std::cout << std::left << std::setw(18) << "Congener"
              << std::setw(12) << "Formula"
              << std::setw(12) << "MW (g/mol)"
              << std::setw(12) << "Kd (nM)"
              << std::setw(16) << "Shift (mV)"
              << "P_open (@ -60mV, 20nM)\n";
    std::cout << std::string(86, '-') << "\n";

    for (const auto& c : db.get_congeners()) {
        double p_open = db.estimate_channel_open_probability(c.type, 20.0, -60.0);
        std::cout << std::left << std::setw(18) << c.name
                  << std::setw(12) << c.formula
                  << std::setw(12) << std::fixed << std::setprecision(2) << c.molecular_weight_g_mol
                  << std::setw(12) << c.nav_kd_nanomolar
                  << std::setw(16) << c.activation_shift_mv
                  << std::setprecision(4) << p_open << "\n";
    }

    return 0;
}
