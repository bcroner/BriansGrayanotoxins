#pragma once

#include <string>
#include <vector>
#include <array>
#include <optional>
#include <cstdint>

namespace brians_grayanotoxins {

struct Atom3D {
    uint32_t index;
    std::string element;
    std::array<double, 3> coords; // Angstroms (x, y, z)
    int charge;
};

struct Bond3D {
    uint32_t atom1; // 1-based index per V2000 spec
    uint32_t atom2; // 1-based index per V2000 spec
    uint8_t order;  // 1 = single, 2 = double, 3 = triple
};

struct Molecule3D {
    std::string title;
    std::vector<Atom3D> atoms;
    std::vector<Bond3D> bonds;
};

struct StericReport {
    std::string title;
    size_t atom_count;
    size_t bond_count;
    double radius_of_gyration_angstrom;
    double max_span_angstrom;
    double vdw_steric_energy_kcal_mol;
    size_t severe_clash_count;
    std::array<double, 3> centroid;
};

class ConformationAnalyzer {
public:
    static std::vector<Molecule3D> parse_sdf_file(const std::string& filepath);
    static std::optional<Molecule3D> parse_mol_block(const std::string& block);
    static StericReport analyze_sterics(const Molecule3D& mol);
    static Molecule3D synthesize_gtx_conformer(const std::string& name, bool c14_acetylated, double ring_b_pucker_deg);

private:
    static double get_vdw_radius(const std::string& element) noexcept;
    static double get_atomic_mass(const std::string& element) noexcept;
    static bool are_bonded_1_2_or_1_3(const Molecule3D& mol, uint32_t idx1, uint32_t idx2);
};

} // namespace brians_grayanotoxins
