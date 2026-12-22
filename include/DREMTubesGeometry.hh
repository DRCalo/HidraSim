#ifndef DREMTubesGeometry_h
#define DREMTubesGeometry_h

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

// Layout and readout data shared by the geometry builder and event output.
struct DREMTubesGeometry {
    const char* name;
    int moduleColumns;
    int moduleRows;
    std::vector<int> towerIds; // Row-major grid; -1 denotes an empty slot.
    std::vector<int> sipmTowerIds; // Ordered by SiPM output slot.
    int fiberColumns;
    int fiberRows;
    double moduleLengthMm;
    bool rotateModules;

    int FibersPerType() const { return fiberColumns * fiberRows / 2; }
    std::size_t SiPMChannelCount() const { return sipmTowerIds.size() * FibersPerType(); }
    int SiPMOutputIndex(int slot, int fiberCopyNumber) const {
        return slot * FibersPerType() + fiberCopyNumber;
    }
    int ActiveTowerCount() const;
    int SiPMSlot(int towerId) const;

    static const DREMTubesGeometry& Default();
    static const DREMTubesGeometry* Find(const std::string& name);
    static std::string Names();

private:
    static const std::vector<DREMTubesGeometry>& Layouts();
};

inline const std::vector<DREMTubesGeometry>& DREMTubesGeometry::Layouts() {
    // The first preset is used when the macro omits /tbgeo/geometry.
    static const std::vector<DREMTubesGeometry> layouts = {
        { "tb26", 5, 20,
            {
             -1, -1,  0, -1, -1,
             -1,  1,  2,  3, -1,
             -1,  4,  5,  6, -1,
             -1,  7,  8,  9, -1,
             10, 11, 12, 13, 14,
             15, 16, 17, 18, 19,
             20, 21, 22, 23, 24,
             25, 26, 27, 28, 29,
             30, 31, 32, 33, 34,
             35, 36, 37, 38, 39,
             40, 41, 42, 43, 44,
             45, 46, 47, 48, 49,
             50, 51, 52, 53, 54,
             55, 56, 57, 58, 59,
             60, 61, 62, 63, 64,
             65, 66, 67, 68, 69,
             -1, 70, 71, 72, -1,
             -1, 73, 74, 75, -1,
             -1, 76, 77, 78, -1,
             -1, -1, 79, -1, -1
            },
            // The second SiPM column (408–411) is on the beam-right side.
            {27, 32, 37, 42, 47, 52, 28, 33, 38, 43},
            64, 16, 2500., false
        },
        { "tb21", 3, 3,
            {
              3,  2,  1,
              5,  0,  4,
              8,  7,  6
            },
            {0},
            16, 20, 1000., false
        },
        { "Hidra84Towers", 24, 5,
            {
             -1, -1, -1, -1, -1, -1, -1,  0,  1,  2,  3,  4,  5,  6,  7,  8,  9, -1, -1, -1, -1, -1, -1, -1,
             -1, -1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, -1, -1,
             30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53,
             -1, -1, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, -1, -1,
             -1, -1, -1, -1, -1, -1, -1, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, -1, -1, -1, -1, -1, -1, -1
            },
            {37, 38, 39, 40, 41, 42, 43, 44, 45, 46},
            64, 16, 2500., true
        },
        { "tb24", 3, 12,
            {
              0,  1,  2,
              3,  4,  5,
              6,  7,  8,
              9, 10, 11,
             12, 13, 14,
             15, 16, 17,
             18, 19, 20,
             21, 22, 23,
             24, 25, 26,
             27, 28, 29,
             30, 31, 32,
             33, 34, 35
            },
            {16, 19, 22},
            64, 16, 2500., false
        },
        { "tb25", 5, 18,
            {
             -1, -1,  0, -1, -1,
             -1,  1,  2,  3, -1,
             -1,  4,  5,  6, -1,
             -1,  7,  8,  9, -1,
             10, 11, 12, 13, 14,
             15, 16, 17, 18, 19,
             20, 21, 22, 23, 24,
             25, 26, 27, 28, 29,
             30, 31, 32, 33, 34,
             35, 36, 37, 38, 39,
             40, 41, 42, 43, 44,
             45, 46, 47, 48, 49,
             50, 51, 52, 53, 54,
             55, 56, 57, 58, 59,
             -1, 60, 61, 62, -1,
             -1, 63, 64, 65, -1,
             -1, 66, 67, 68, -1,
             -1, -1, 69, -1, -1
            },
            {17, 22, 27, 32, 37, 42, 47, 52},
            64, 16, 2500., false
        },
    };
    return layouts;
}

inline int DREMTubesGeometry::ActiveTowerCount() const {
    return std::count_if(towerIds.begin(), towerIds.end(), [](int id) { return id >= 0; });
}

inline int DREMTubesGeometry::SiPMSlot(int towerId) const {
    const auto slot = std::find(sipmTowerIds.begin(), sipmTowerIds.end(), towerId);
    return slot == sipmTowerIds.end() ? -1 : slot - sipmTowerIds.begin();
}

inline const DREMTubesGeometry& DREMTubesGeometry::Default() {
    return Layouts().front();
}

inline const DREMTubesGeometry* DREMTubesGeometry::Find(const std::string& name) {
    for (const auto& layout : Layouts()) {
        if (name == layout.name) return &layout;
    }
    return nullptr;
}

inline std::string DREMTubesGeometry::Names() {
    std::string names;
    for (const auto& layout : Layouts()) {
        if (!names.empty()) names += ' ';
        names += layout.name;
    }
    return names;
}

#endif
