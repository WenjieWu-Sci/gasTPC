/// @file IonizationModel.cc
/// @brief Fano-factor fluctuations + exponential electron attachment.

#include "IonizationModel.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <random>

IonizationModel::IonizationModel(const GasProperties& gas, std::uint32_t seed)
    : fGas(gas),
      fSeed(seed),
      fRng(seed),
      fNormalDist(0.0, 1.0)
{}

double IonizationModel::MeanIonPairs(double energyDeposit_eV) const {
    if (fGas.wValue <= 0.0) return 0.0;
    return energyDeposit_eV / fGas.wValue;
}

int IonizationModel::ComputeElectrons(double energyDeposit_eV,
                                       double driftDistance_cm) const {
    const double mean = MeanIonPairs(energyDeposit_eV);
    if (mean <= 0.0) return 0;

    // ---- Fano-factor fluctuation (Gaussian approximation) ----------------
    const double sigma = std::sqrt(fGas.fanoFactor * mean);
    const double nRaw  = mean + sigma * fNormalDist(fRng);
    int nElectrons = static_cast<int>(std::max(0.0, std::round(nRaw)));

    // ---- Electron attachment (exponential survival probability) ----------
    if (fGas.attachmentCoeff > 0.0 && driftDistance_cm > 0.0 && nElectrons > 0) {
        const double survival = std::exp(-fGas.attachmentCoeff * driftDistance_cm);
        std::binomial_distribution<int> binom(nElectrons, survival);
        nElectrons = binom(fRng);
    }

    return nElectrons;
}

bool IonizationModel::EventGaussianDomain(double mean, double fano) {
    return std::isfinite(mean) && std::isfinite(fano) && mean >= 1000.0 &&
           fano > 0.0 && fano * mean >= 100.0 && mean >= 100.0 * fano;
}

EventIonization IonizationModel::ComputeEventElectrons(
    const std::vector<double>& eion_eV,
    const std::vector<double>& driftDistance_cm) const {
    if (eion_eV.size() != driftDistance_cm.size())
        throw std::runtime_error("EventIonization: energy/drift vector size mismatch");
    if (!std::isfinite(fGas.wValue) || fGas.wValue <= 0.0 ||
        !std::isfinite(fGas.fanoFactor) || fGas.fanoFactor < 0.0 ||
        !std::isfinite(fGas.attachmentCoeff) || fGas.attachmentCoeff < 0.0)
        throw std::runtime_error("EventIonization: invalid gas parameters");

    EventIonization result;
    result.primary.assign(eion_eV.size(), 0);
    result.surviving.assign(eion_eV.size(), 0);
    long double totalEion = 0.0L;
    for (std::size_t i = 0; i < eion_eV.size(); ++i) {
        if (!std::isfinite(eion_eV[i]) || eion_eV[i] < 0.0)
            throw std::runtime_error("EventIonization: Eion must be finite and >= 0");
        if (!std::isfinite(driftDistance_cm[i]) || driftDistance_cm[i] < 0.0)
            throw std::runtime_error("EventIonization: drift must be finite and >= 0");
        totalEion += static_cast<long double>(eion_eV[i]);
    }
    if (!std::isfinite(totalEion))
        throw std::runtime_error("EventIonization: non-finite total Eion");
    if (totalEion == 0.0L) return result; // No event draw for empty/zero-Eion input.

    const double mean = static_cast<double>(totalEion / fGas.wValue);
    long long total = 0;
    if (fGas.fanoFactor == 0.0) {
        if (!std::isfinite(mean) || mean != std::round(mean))
            throw std::runtime_error("EventIonization: F=0 requires an exactly integer mean");
        if (mean > static_cast<double>(std::numeric_limits<long long>::max()))
            throw std::runtime_error("EventIonization: integer count overflow");
        total = static_cast<long long>(mean);
    } else {
        if (!EventGaussianDomain(mean, fGas.fanoFactor))
            throw IonizationDomainError(
                "EventIonization: positive total outside declared Gaussian domain "
                "(mean>=1000, F*mean>=100, mean>=100*F)");
        // Same Gaussian-round/clamp kernel as the legacy diagnostic, but called
        // exactly once for the event total, never independently for each step.
        const double sigma = std::sqrt(fGas.fanoFactor * mean);
        const double raw = mean + sigma * fNormalDist(fRng);
        if (!std::isfinite(raw) || raw > static_cast<double>(std::numeric_limits<long long>::max()))
            throw std::runtime_error("EventIonization: non-finite or overflowing count");
        total = static_cast<long long>(std::max(0.0, std::round(raw)));
    }
    result.totalPrimary = total;

    // Conditional multinomial allocation. Zero-weight segments never consume
    // random draws; the last positive segment receives the exact remainder.
    long long remaining = total;
    long double remainingWeight = totalEion;
    std::size_t lastPositive = eion_eV.size();
    for (std::size_t i = 0; i < eion_eV.size(); ++i)
        if (eion_eV[i] > 0.0) lastPositive = i;
    for (std::size_t i = 0; i < eion_eV.size(); ++i) {
        if (eion_eV[i] == 0.0) continue;
        if (i == lastPositive) {
            result.primary[i] = remaining;
            remaining = 0;
            break;
        }
        if (remaining == 0) break;
        const long double fraction = static_cast<long double>(eion_eV[i]) / remainingWeight;
        double p = static_cast<double>(fraction);
        if (!std::isfinite(p)) throw std::runtime_error("EventIonization: invalid multinomial weight");
        p = std::max(0.0, std::min(1.0, p));
        std::binomial_distribution<long long> binom(remaining, p);
        result.primary[i] = binom(fRng);
        remaining -= result.primary[i];
        remainingWeight -= static_cast<long double>(eion_eV[i]);
        if (remainingWeight < 0.0L && remainingWeight > -1e-12L * totalEion)
            remainingWeight = 0.0L;
    }
    if (remaining != 0)
        throw std::runtime_error("EventIonization: multinomial conservation failure");

    result.surviving = result.primary;
    result.totalSurviving = result.totalPrimary;
    if (fGas.attachmentCoeff > 0.0) {
        result.totalSurviving = 0;
        for (std::size_t i = 0; i < result.primary.size(); ++i) {
            if (result.primary[i] > 0 && driftDistance_cm[i] > 0.0) {
                const double survival = std::exp(-fGas.attachmentCoeff * driftDistance_cm[i]);
                std::binomial_distribution<long long> binom(result.primary[i], survival);
                result.surviving[i] = binom(fRng);
            }
            result.totalSurviving += result.surviving[i];
        }
    }
    return result;
}
