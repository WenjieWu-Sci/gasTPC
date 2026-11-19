/// @file DoubleBetaGenerator.cc
/// @brief Reference double-beta sampling without external dependencies.

#include "DoubleBetaGenerator.hh"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace {
constexpr double kMeKeV = 510.99895069;
constexpr double kAlpha = 7.2973525643e-3;
constexpr double kPi = 3.141592653589793238462643383279502884;

double Beta(double kineticKeV) {
    const double total = kineticKeV + kMeKeV;
    return std::sqrt(kineticKeV * (kineticKeV + 2.0 * kMeKeV)) / total;
}

std::complex<double> LogGammaComplex(std::complex<double> z) {
    // Lanczos approximation, valid for Re(z)>0 and suitable for large |Im(z)|.
    static constexpr double coefficients[] = {
        0.99999999999980993, 676.5203681218851, -1259.1392167224028,
        771.32342877765313, -176.61502916214059, 12.507343278686905,
        -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7};
    z -= 1.0;
    std::complex<double> x(coefficients[0], 0.0);
    for (int i = 1; i < 9; ++i) x += coefficients[i] / (z + static_cast<double>(i));
    const std::complex<double> t = z + 7.5;
    return 0.91893853320467274178 + (z + 0.5) * std::log(t) - t + std::log(x);
}

SourceDirection Normalize(SourceDirection v) {
    const double norm = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    if (!(norm > 0.0) || !std::isfinite(norm))
        throw std::runtime_error("DoubleBetaGenerator: zero orientation basis");
    return {v.x / norm, v.y / norm, v.z / norm};
}
SourceDirection Cross(const SourceDirection& a, const SourceDirection& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
SourceDirection Add(const SourceDirection& a, const SourceDirection& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
SourceDirection Scale(double a, const SourceDirection& v) {
    return {a * v.x, a * v.y, a * v.z};
}
} // namespace

DoubleBetaGenerator::DoubleBetaGenerator(const std::string& isotope, int cdfBins)
    : fInfo{isotope, 0.0, 0}, fBins(cdfBins) {
    if (isotope == "Xe136") {
        fInfo.qKeV = 2457.8;
        fInfo.daughterZ = 56;
    } else if (isotope == "Se82") {
        fInfo.qKeV = 2997.9;
        fInfo.daughterZ = 36;
    } else {
        throw std::runtime_error("DoubleBetaGenerator: unknown isotope '" + isotope + "'");
    }
    if (cdfBins < 64)
        throw std::runtime_error("DoubleBetaGenerator: require cdfBins>=64");
    BuildCdf();
}

DoubleBetaGenerator::DoubleBetaGenerator(double qKeV, int daughterZ, int cdfBins)
    : fInfo{"custom", qKeV, daughterZ}, fBins(cdfBins) {
    if (!std::isfinite(qKeV) || qKeV <= 0.0 || daughterZ <= 0 || cdfBins < 64)
        throw std::runtime_error("DoubleBetaGenerator: require Q>0, Z>0 and cdfBins>=64");
    BuildCdf();
}

void DoubleBetaGenerator::BuildCdf() {
    fX.resize(fBins + 1);
    fCdf.assign(fBins + 1, 0.0L);
    long double betaIntegral = 0.0L;
    long double allT1Integral = 0.0L, allT1Second = 0.0L;
    long double acceptedWeight = 0.0L;
    long double acceptedT1Integral = 0.0L, acceptedT1Second = 0.0L;
    for (int i = 0; i <= fBins; ++i) fX[i] = static_cast<long double>(i) / fBins;
    for (int i = 0; i < fBins; ++i) {
        const double t0 = static_cast<double>(fX[i] * fInfo.qKeV);
        const double t1 = static_cast<double>(fX[i + 1] * fInfo.qKeV);
        const long double w0 = UnnormalizedPdf(t0), w1 = UnnormalizedPdf(t1);
        const long double dx = fX[i + 1] - fX[i];
        fCdf[i + 1] = fCdf[i] + 0.5L * (w0 + w1) * dx;
        const long double beta0 = Beta(t0) * Beta(fInfo.qKeV - t0);
        const long double beta1 = Beta(t1) * Beta(fInfo.qKeV - t1);
        betaIntegral += 0.5L * (w0 * beta0 + w1 * beta1) * dx;
        allT1Integral += 0.5L * (w0 * t0 + w1 * t1) * dx;
        allT1Second += 0.5L * (w0 * t0 * t0 + w1 * t1 * t1) * dx;
        const long double acceptance0 = 0.25L - beta0 / 16.0L;
        const long double acceptance1 = 0.25L - beta1 / 16.0L;
        acceptedWeight += 0.5L * (w0 * acceptance0 + w1 * acceptance1) * dx;
        acceptedT1Integral += 0.5L * (w0 * acceptance0 * t0 + w1 * acceptance1 * t1) * dx;
        acceptedT1Second += 0.5L * (w0 * acceptance0 * t0 * t0 + w1 * acceptance1 * t1 * t1) * dx;
    }
    fTotalWeight = fCdf.back();
    if (!(fTotalWeight > 0.0L) || !std::isfinite(fTotalWeight))
        throw std::runtime_error("DoubleBetaGenerator: CDF normalization failed");
    fMeanBetaProduct = betaIntegral / fTotalWeight;
    fAllT1Mean = allT1Integral / fTotalWeight;
    fAcceptedT1Mean = acceptedT1Integral / acceptedWeight;
    fAllT1Second = allT1Second / fTotalWeight;
    fAcceptedT1Second = acceptedT1Second / acceptedWeight;
}

double DoubleBetaGenerator::LogGammaAbs2(double gamma, double y) {
    if (!std::isfinite(gamma) || gamma <= 0.0 || !std::isfinite(y))
        throw std::runtime_error("DoubleBetaGenerator: invalid log-Gamma argument");
    return 2.0 * std::real(LogGammaComplex({gamma, y}));
}

double DoubleBetaGenerator::FermiLogShape(double T_keV) const {
    if (!std::isfinite(T_keV) || T_keV <= 0.0 || T_keV >= fInfo.qKeV)
        throw std::runtime_error("DoubleBetaGenerator: Fermi shape requires an interior energy");
    const double p = std::sqrt(T_keV * (T_keV + 2.0 * kMeKeV));
    const double pHat = p / kMeKeV;
    const double total = T_keV + kMeKeV;
    const double gamma = std::sqrt(1.0 - std::pow(kAlpha * fInfo.daughterZ, 2));
    const double y = kAlpha * fInfo.daughterZ * total / p;
    return 2.0 * (gamma - 1.0) * std::log(pHat) + kPi * y + LogGammaAbs2(gamma, y);
}

double DoubleBetaGenerator::UnnormalizedPdf(double T1_keV) const {
    if (!std::isfinite(T1_keV) || T1_keV < 0.0 || T1_keV > fInfo.qKeV)
        throw std::runtime_error("DoubleBetaGenerator: T1 outside [0,Q]");
    // The endpoint limit is analytic: FC~1/p_hat, hence p*E*FC~p_hat->0.
    // Do not truncate soft electrons; only the exactly zero-measure endpoint is zero.
    if (T1_keV == 0.0 || T1_keV == fInfo.qKeV) return 0.0;
    const double t2 = fInfo.qKeV - T1_keV;
    const double e1 = T1_keV + kMeKeV, e2 = t2 + kMeKeV;
    const double p1 = std::sqrt(T1_keV * (T1_keV + 2.0 * kMeKeV));
    const double p2 = std::sqrt(t2 * (t2 + 2.0 * kMeKeV));
    const long double logWeight = std::log(p1 * e1 * p2 * e2) +
                                  FermiLogShape(T1_keV) + FermiLogShape(t2);
    return static_cast<double>(std::exp(logWeight));
}

double DoubleBetaGenerator::AcceptanceAngle(double theta) {
    if (!std::isfinite(theta) || theta < 0.0 || theta > kPi)
        throw std::runtime_error("DoubleBetaGenerator: theta outside [0,pi]");
    return (kPi - theta) / (2.0 * kPi);
}

double DoubleBetaGenerator::AcceptanceAtT(double T_keV) const {
    if (!std::isfinite(T_keV) || T_keV < 0.0 || T_keV > fInfo.qKeV)
        throw std::runtime_error("DoubleBetaGenerator: acceptance T outside [0,Q]");
    return 0.25 - Beta(T_keV) * Beta(fInfo.qKeV - T_keV) / 16.0;
}

double DoubleBetaGenerator::SampleU(double betaProduct, double uniform) const {
    if (!std::isfinite(betaProduct) || betaProduct < 0.0 || betaProduct > 1.0)
        throw std::runtime_error("DoubleBetaGenerator: betaProduct outside [0,1]");
    if (!std::isfinite(uniform) || uniform < 0.0 || uniform > 1.0)
        throw std::runtime_error("DoubleBetaGenerator: uniform input outside [0,1]");
    if (uniform == 0.0) return -1.0;
    if (uniform == 1.0) return 1.0;
    // Solve Y=(u+1)/2-b*(u^2-1)/4. This rational form avoids cancellation
    // for both tiny b and the lower tail, rather than subtracting nearby roots.
    const long double discriminant = 1.0L + 2.0L * betaProduct +
        static_cast<long double>(betaProduct) * betaProduct - 4.0L * betaProduct * uniform;
    const long double u = (4.0L * uniform - 2.0L - betaProduct) /
        (1.0L + std::sqrt(discriminant));
    if (!std::isfinite(u) || u < -1.0L - 1e-12L || u > 1.0L + 1e-12L)
        throw std::runtime_error("DoubleBetaGenerator: conditional-u inversion failed");
    // Only a tiny floating excursion is clamped; model/domain errors still fail.
    return static_cast<double>(std::max(-1.0L, std::min(1.0L, u)));
}

DoubleBetaKinematics DoubleBetaGenerator::SampleKinematics(const Uniform01& uniform) {
    const long double target = uniform() * fTotalWeight;
    const auto it = std::lower_bound(fCdf.begin(), fCdf.end(), target);
    const int right = std::min<int>(fBins, std::max<int>(1, static_cast<int>(it - fCdf.begin())));
    const int left = right - 1;
    const long double denominator = fCdf[right] - fCdf[left];
    const long double fraction = denominator > 0 ? (target - fCdf[left]) / denominator : 0.0L;
    const double t1 = static_cast<double>((fX[left] + fraction * (fX[right] - fX[left])) * fInfo.qKeV);
    const double t2 = fInfo.qKeV - t1;
    return {t1, t2, SampleU(Beta(t1) * Beta(t2), uniform()), Beta(t1), Beta(t2)};
}

DoubleBetaCandidate DoubleBetaGenerator::SampleCandidate(const Uniform01& uniform) {
    const auto kinematics = SampleKinematics(uniform);
    const double mu1 = 2.0 * uniform() - 1.0;
    const double phi1 = 2.0 * kPi * uniform();
    const double transverse1 = std::sqrt(std::max(0.0, 1.0 - mu1 * mu1));
    const SourceDirection d1 = Normalize({transverse1 * std::cos(phi1),
                                         transverse1 * std::sin(phi1), mu1});
    const SourceDirection reference = std::abs(d1.z) < 0.9
        ? SourceDirection{0.0, 0.0, 1.0} : SourceDirection{0.0, 1.0, 0.0};
    const auto e2 = Normalize(Cross(reference, d1));
    const auto e3 = Normalize(Cross(d1, e2));
    const double theta = std::acos(std::max(-1.0, std::min(1.0, kinematics.u)));
    const double rho = 2.0 * kPi * uniform();
    const auto d2 = Normalize(Add(Scale(kinematics.u, d1),
        Scale(std::sin(theta), Add(Scale(std::cos(rho), e2), Scale(std::sin(rho), e3)))));
    DoubleBetaCandidate candidate;
    candidate.candidateId = fNextCandidateId++;
    candidate.kinematics = kinematics;
    candidate.direction1 = d1;
    candidate.direction2 = d2;
    candidate.accepted = d1.z > 0.0 && d2.z > 0.0;
    return candidate;
}

std::vector<DoubleBetaCandidate> DoubleBetaGenerator::SampleAccepted(const Uniform01& uniform) {
    std::vector<DoubleBetaCandidate> attempts;
    for (int i = 0; i < 100000; ++i) {
        auto candidate = SampleCandidate(uniform);
        attempts.push_back(candidate);
        if (candidate.accepted) return attempts;
    }
    throw std::runtime_error("DoubleBetaGenerator: no inward candidate after 100000 complete draws");
}
