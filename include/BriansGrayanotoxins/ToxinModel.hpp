#pragma once

#include <string>
#include <vector>
#include <cstdint>

namespace brians_grayanotoxins {

enum class CongenerType : uint8_t {
    GTX_I,   // Grayanotoxin I (Andromedotoxin)
    GTX_II,  // Grayanotoxin II
    GTX_III, // Grayanotoxin III
    GTX_IV,  // Grayanotoxin IV
    Rhomotoxin
};

struct MolecularDescriptor {
    CongenerType type;
    std::string name;
    std::string formula;
    double molecular_weight_g_mol;
    double nav_kd_nanomolar;      // Dissociation constant at Nav1.x site 2
    double activation_shift_mv;   // Hyperpolarizing shift in activation threshold
    bool c14_acetylated;
};

struct BotanicalSource {
    std::string species;
    std::string common_name;
    std::string primary_region;
    std::vector<CongenerType> dominant_congeners;
    double typical_nectar_ppm;
};

class ToxinDatabase {
public:
    ToxinDatabase();
    const std::vector<MolecularDescriptor>& get_congeners() const noexcept;
    const std::vector<BotanicalSource>& get_sources() const noexcept;
    double estimate_channel_open_probability(CongenerType type, double concentration_nm, double membrane_potential_mv) const;

private:
    std::vector<MolecularDescriptor> congeners_;
    std::vector<BotanicalSource> sources_;
};

} // namespace brians_grayanotoxins
