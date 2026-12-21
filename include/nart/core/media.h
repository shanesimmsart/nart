#pragma once

#include <array>
#include <utility>

#include "geometry.h"
#include "rng.h"
#include "sampling.h"

// EXPIERMENTAL
#define HOMO 0
#define BOUNDED 0
#define PWC 1
#define PWC2 1

struct DensityGrid {
    DensityGrid(uint8_t resolutionX, uint8_t resolutionY, uint8_t resolutionZ,
                std::vector<float> density)
        : resolutionX(resolutionX),
          resolutionY(resolutionY),
          resolutionZ(resolutionZ),
          density(std::move(density)) {}

    float LookUp(uint8_t x, uint8_t y, uint8_t z) const;

    // p is within [0, 1)^3
    float LookUp(glm::vec3 p) const;

    uint8_t resolutionX = 0, resolutionY = 0, resolutionZ = 0;
    std::vector<float> density;
};

using DensityGridPtr = std::unique_ptr<DensityGrid>;

struct MajorantGrid {
    MajorantGrid(const DensityGrid& densityGrid, float sigma_maj);

    float LookUp(uint8_t x, uint8_t y, uint8_t z) const;

#if HOMO
    static constexpr uint8_t width = 1;
#else
    // MajorantGrid is always 16^3
    static constexpr uint8_t width = 16;
#endif
    static constexpr uint16_t size = width * width * width;
    static constexpr float invWidth = 1.f / static_cast<float>(width);
    std::array<float, size> majorants;
    float sigma_maj = 0.f;
};

using MajorantGridPtr = std::unique_ptr<MajorantGrid>;

struct RayMajorantSegment {
    RayMajorantSegment() {}

    RayMajorantSegment(float sigma_maj, float tMin, float tMax)
        : sigma_maj(sigma_maj), tMin(tMin), tMax(tMax) {}

    float sigma_maj = 0.f;
    float tMin = Infinity;
    float tMax = 0.f;
};

class RayMajorantIterator {
public:
    RayMajorantIterator() {}

    RayMajorantIterator(const Ray& ray, const glm::vec3& boundsMin,
                        const glm::vec3& boundsMax, MajorantGrid* majorantGrid,
                        float tMin, float tMax);

    bool Next(RayMajorantSegment& seg);

private:
    // majorantGrid has life time of Medium
    MajorantGrid* majorantGrid = nullptr;
    float tMin = Infinity;
    float tCurrent = Infinity;
    float tMax = 0.f;
    uint32_t currentIndex, finalIndex;
    glm::vec3 nextCrossing;
    glm::vec3 crossDistance;
    glm::ivec3 stepAxis;
    glm::ivec3 currentVoxel;
    bool done = false;
    static constexpr float rayBias = 0.0001f;
};

class PhaseFunction {
public:
    PhaseFunction() {}

    float SamplePhaseFunction(glm::vec2 sample2D, glm::vec3& wi, float& pdf);
};

struct MediumProperties {
    MediumProperties() {}

    MediumProperties(PhaseFunction pf, float sigma_a, float sigma_s,
                     glm::vec3 Le)
        : pf(pf), sigma_a(sigma_a), sigma_s(sigma_s), Le(Le) {}

    PhaseFunction pf;
    float sigma_a = 0.f, sigma_s = 0.f;
    glm::vec3 Le = glm::vec3(0.f);
};

class Medium {
public:
    Medium(glm::vec3 boundsMin, glm::vec3 boundsMax, float sigma_a,
           float sigma_s, glm::vec3 Le, DensityGrid densityGrid)
        : boundsMin(boundsMin),
          boundsMax(boundsMax),
          sigma_a(sigma_a),
          sigma_s(sigma_s),
          Le(Le),
          densityGrid(densityGrid),
          majorantGrid(MajorantGrid(densityGrid, sigma_a + sigma_s)) {}

#if PWC
    bool SampleMedium(glm::vec3(p), MediumProperties& mp, float sigma_maj);
#else
    bool SampleMedium(glm::vec3(p), MediumProperties& mp);
#endif

    bool SampleRay(const Ray& ray, RayMajorantIterator& iter);

private:
    float sigma_a, sigma_s;
    glm::vec3 Le;
    DensityGrid densityGrid;
    MajorantGrid majorantGrid;
    glm::vec3 boundsMin, boundsMax;
};

using MediumPtr = std::unique_ptr<Medium>;

// callback() must have the following signature:
// bool callback(glm::vec3 p, MediumProperties mp, float T_maj, float
// sigma_maj);

template <typename F>
#if BOUNDED
void SampleT_maj(float u, Ray ray, RNG& rng, float& weight, F callback) {
#elif PWC2
void SampleT_maj(float u, Ray ray, RNG& rng, float& weight, F callback) {
#else
void SampleT_maj(float u, Ray ray, RNG& rng, F callback) {
#endif
    RayMajorantIterator iter;
    if (!ray.medium) return;
    if (!ray.medium->SampleRay(ray, iter)) return;

    bool done = false;
    float T_maj = 1.f;

    while (!done) {
        // Attempt to sample segment
        RayMajorantSegment seg;
        // I think this is returning a segment when it shouldn't be
        if (!iter.Next(seg)) {
            done = true;
            break;
        }
        if (seg.sigma_maj == 0.f) {
            continue;
        }

#if !PWC2
        float tMin = seg.tMin;
#else
        // Physical distance
        float t_physical = seg.tMin;
        float tMin_physical = seg.tMin;
        float tMax_physical = seg.tMax;
        // Distance in optical depth space
        float tMin_ods = 0.f;
        float tMax_ods = (seg.tMax - seg.tMin) * seg.sigma_maj;
#endif

        while (true) {
            // Attempt to sample within segment
#if BOUNDED
            // TODO: Fully understand why we can add to tMin instead of replacing
            float tExtend = seg.tMax + 0.1f;
            float t = tMin + SampleExponentialDecayBounded(rng.UniformFloat(), seg.sigma_maj,
                      seg.tMin, tExtend);
            weight *= 1.f - glm::exp(-seg.sigma_maj * (tExtend - seg.tMin));
#elif PWC2
            float tExtend_ods = ((seg.tMax - seg.tMin) + 0.1f) * seg.sigma_maj;
            // sigma_maj == 1 in optical depth space
            float t_ods = tMin_ods + SampleExponentialDecayBounded(rng.UniformFloat(), 1.f,
                      0.f, tExtend_ods);
            weight *= 1.f - glm::exp(-tExtend_ods);
#else
            float t = tMin +
                      SampleExponentialDecay(rng.UniformFloat(), seg.sigma_maj);
#endif

#if !PWC2
            // u = rng.UniformFloat();
            if (t < seg.tMax) {
                // Check for a real scattering event
                // True means null scattering, keep going
                glm::vec3 p = ray.o + (ray.d * t);
#else
            if (t_ods < tMax_ods) {
                // Check for a real scattering event
                // True means null scattering, keep going
                t_physical = tMin_physical + (t_ods / seg.sigma_maj);
                glm::vec3 p = ray.o + (ray.d * t_physical);
#endif
                MediumProperties mp;

// TODO: CONTINUE FROM HERE
#if PWC
                if (!ray.medium->SampleMedium(p, mp, seg.sigma_maj)) {
#else
                if (!ray.medium->SampleMedium(p, mp)) {
#endif
                    // We have left the medium
                    done = true;
                    break;
                }

                if (!callback(p, mp, T_maj, seg.sigma_maj)) {
                    // Real scattering event
#if PWC2
                    float dt = t_physical - tMin_physical;
#else
                    float dt = t - tMin;
#endif
                    T_maj *= glm::exp(-seg.sigma_maj * dt);
                    done = true;
                    break;
                }

                // If we keep going, start sampling from current point
                T_maj = 1.f;
#if PWC2
                tMin_physical = t_physical;
                tMin_ods = t_ods;
#else
                tMin = t;
#endif
            }

            else {
                float dt = seg.tMax - seg.tMin;
                T_maj *= glm::exp(-seg.sigma_maj * dt);
#if BOUNDED
                float pPhysical = glm::exp(-seg.sigma_maj * seg.tMax);
                float pBiased = pPhysical - glm::exp(-seg.sigma_maj * tExtend);
                if (pBiased > 0.f) {
                    weight *= pPhysical / pBiased;
                }
#elif PWC2
                float pPhysical = glm::exp(-tMax_ods);
                float pBiased = pPhysical - glm::exp(-tExtend_ods);
                if (pBiased > 0.f) {
                    weight *= pPhysical / pBiased;
                }
#endif
                break;
            }
        }
    }
}


