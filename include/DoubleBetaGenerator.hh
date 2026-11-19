#pragma once
/// @file DoubleBetaGenerator.hh
/// @brief Light-Majorana reference kinematics and joint inward conditioning.

#include "SourceDistributions.hh"

#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <vector>

using Uniform01 = std::function<double()>;

struct DoubleBetaIsotope {
    std::string name;
    double qKeV;
    int daughterZ;
};

struct DoubleBetaKinematics {
    double T1_keV, T2_keV, u, beta1, beta2;
};

struct DoubleBetaCandidate {
    std::int64_t candidateId = 0;
    bool accepted = false;
    std::optional<int> eventId;
    DoubleBetaKinematics kinematics{};
    SourceDirection direction1{};
    SourceDirection direction2{};
};

class DoubleBetaGenerator {
public:
    explicit DoubleBetaGenerator(const std::string& isotope, int cdfBins = 4096);
    DoubleBetaGenerator(double qKeV, int daughterZ, int cdfBins = 4096);

    const DoubleBetaIsotope& Info() const { return fInfo; }
    double TotalWeight() const { return fTotalWeight; }
    double MeanBetaProduct() const { return fMeanBetaProduct; }
    double ExpectedAcceptance() const { return 0.25 - fMeanBetaProduct / 16.0; }
    double ExpectedAllT1Mean() const { return fAllT1Mean; }
    double ExpectedAcceptedT1Mean() const { return fAcceptedT1Mean; }
    double ExpectedAllT1Variance() const { return fAllT1Second - fAllT1Mean * fAllT1Mean; }
    double ExpectedAcceptedT1Variance() const { return fAcceptedT1Second - fAcceptedT1Mean * fAcceptedT1Mean; }

    DoubleBetaKinematics SampleKinematics(const Uniform01& uniform);
    DoubleBetaCandidate SampleCandidate(const Uniform01& uniform);
    /// All complete candidates through the first accepted one; rejected candidates
    /// have eventId=nullopt. The accepted candidate's eventId is assigned by the caller.
    std::vector<DoubleBetaCandidate> SampleAccepted(const Uniform01& uniform);

    double UnnormalizedPdf(double T1_keV) const;
    double FermiLogShape(double T_keV) const;
    double AcceptanceAtT(double T_keV) const;
    /// Public for independent inverse-CDF and boundary validation.
    double SampleU(double betaProduct, double uniform) const;
    static double LogGammaAbs2(double gamma, double y);
    static double AcceptanceAngle(double theta);

private:
    DoubleBetaIsotope fInfo;
    int fBins;
    std::vector<long double> fX, fCdf;
    long double fTotalWeight = 0.0L;
    long double fMeanBetaProduct = 0.0L;
    long double fAllT1Mean = 0.0L;
    long double fAcceptedT1Mean = 0.0L;
    long double fAllT1Second = 0.0L;
    long double fAcceptedT1Second = 0.0L;
    std::int64_t fNextCandidateId = 0;

    void BuildCdf();
};
