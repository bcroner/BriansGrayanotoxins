#include "BriansGrayanotoxins/ToxinModel.hpp"
#include <cmath>
#include <algorithm>

namespace brians_grayanotoxins {

ToxinDatabase::ToxinDatabase() {
    congeners_ = {
        {CongenerType::GTX_I,   "Grayanotoxin I",   "C22H36O7", 412.52, 12.5, -35.0, true},
        {CongenerType::GTX_II,  "Grayanotoxin II",  "C20H32O5", 352.47, 48.0, -22.0, false},
        {CongenerType::GTX_III, "Grayanotoxin III", "C20H34O6", 370.48, 18.2, -31.5, false},
        {CongenerType::GTX_IV,  "Grayanotoxin IV",  "C22H34O6", 394.50, 34.0, -25.0, true}
    };

    sources_ = {
        {"Rhododendron ponticum", "Pontic Rhododendron", "Black Sea / Anatolia", {CongenerType::GTX_I, CongenerType::GTX_III}, 45.0},
        {"Rhododendron luteum",   "Yellow Azalea",       "Eastern Europe / Caucasus", {CongenerType::GTX_II, CongenerType::GTX_III}, 32.0},
        {"Kalmia latifolia",      "Mountain Laurel",     "Eastern North America", {CongenerType::GTX_I, CongenerType::GTX_II}, 28.5},
        {"Pieris japonica",       "Japanese Andromeda",  "East Asia", {CongenerType::GTX_I, CongenerType::GTX_IV}, 38.0}
    };
}

const std::vector<MolecularDescriptor>& ToxinDatabase::get_congeners() const noexcept {
    return congeners_;
}

const std::vector<BotanicalSource>& ToxinDatabase::get_sources() const noexcept {
    return sources_;
}

double ToxinDatabase::estimate_channel_open_probability(
    CongenerType type, double concentration_nm, double membrane_potential_mv) const {
    auto it = std::find_if(congeners_.begin(), congeners_.end(),
        [type](const auto& c) { return c.type == type; });
    if (it == congeners_.end()) return 0.0;

    // Hill-Langmuir occupancy at Neurotoxin Receptor Site 2
    double occupancy = concentration_nm / (concentration_nm + it->nav_kd_nanomolar);
    
    // Boltzmann activation curve shifted by toxin-induced hyperpolarization
    double v_half_base = -25.0;
    double v_half_effective = v_half_base + (occupancy * it->activation_shift_mv);
    double slope_factor = 6.5;

    return 1.0 / (1.0 + std::exp((v_half_effective - membrane_potential_mv) / slope_factor));
}

} // namespace brians_grayanotoxins
