#ifndef DREMTubesGeometry_h
#define DREMTubesGeometry_h

#include <string>
#include <vector>

// Layout and readout data shared by the geometry builder and event output.
struct DREMTubesGeometry {
    static constexpr const char* DefaultName = "tb25";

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
    int ActiveTowerCount() const;
    int SiPMSlot(int towerId) const;

    static const DREMTubesGeometry* Find(const std::string& name);
    static std::string Names();
};

#endif
