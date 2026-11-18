// S2c-2 focused event-level ionization tests and compact MC diagnostics.
#include "GasProperties.hh"
#include "IonizationModel.hh"
#include "RandomSeeds.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Real = long double;
using Vec3 = std::array<Real, 3>;
constexpr int kMc = 30000;
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}
template <class F> void Reject(F action, const std::string& text) {
    try { action(); } catch (const std::runtime_error& e) {
        Check(std::string(e.what()).find(text) != std::string::npos, e.what());
        return;
    }
    throw std::runtime_error("Expected rejection containing " + text);
}
std::vector<double> Weights(double total, const std::vector<double>& fractions) {
    std::vector<double> result;
    for (double f : fractions) result.push_back(total * f);
    return result;
}
struct One {
    Real mean = 0, variance = 0, meanSE = 0, varianceSE = 0;
};
One Summarize(const std::vector<Vec3>& x, int column) {
    const Real n = x.size();
    Real mean = 0;
    for (const auto& row : x) mean += row[column];
    mean /= n;
    Real m2 = 0, m4 = 0, unbiased = 0;
    for (const auto& row : x) {
        const Real d = row[column] - mean;
        m2 += d * d;
        m4 += d * d * d * d;
        unbiased += d * d;
    }
    m2 /= n;
    m4 /= n;
    One out;
    out.mean = mean;
    out.variance = unbiased / (n - 1);
    out.meanSE = std::sqrt(m2 / n);
    out.varianceSE = std::sqrt(std::max<Real>(0, m4 - m2 * m2) / n);
    return out;
}
struct Two { Real covariance = 0, covarianceSE = 0; };
Two Covariance(const std::vector<Vec3>& x, int a, int b, Real ma, Real mb) {
    const Real n = x.size();
    Real cov = 0, fourth = 0;
    for (const auto& row : x) {
        const Real d = (row[a] - ma) * (row[b] - mb);
        cov += d;
        fourth += d * d;
    }
    const Real population = cov / n;
    return {cov / (n - 1), std::sqrt(std::max<Real>(0, fourth / n - population * population) / n)};
}
std::vector<Vec3> Samples(const GasProperties& gas, const std::vector<double>& fractions,
                          double mean, std::uint32_t seed, int count = kMc) {
    const double total = mean * gas.wValue;
    const auto weights = Weights(total, fractions);
    const std::vector<double> drift(weights.size(), 0.0);
    IonizationModel model(gas, seed);
    std::vector<Vec3> result;
    result.reserve(count);
    for (int i = 0; i < count; ++i) {
        const auto event = model.ComputeEventElectrons(weights, drift);
        Check(event.totalPrimary == std::accumulate(event.primary.begin(), event.primary.end(), 0LL),
              "primary conservation in MC");
        Check(event.totalSurviving == std::accumulate(event.surviving.begin(), event.surviving.end(), 0LL),
              "surviving conservation in MC");
        result.push_back({static_cast<Real>(event.totalPrimary), static_cast<Real>(event.primary[0]),
                          static_cast<Real>(event.primary.size() > 1 ? event.primary[1] : 0)});
        // The three-column fixture is used only for the three-positive-weight case.
        if (event.primary.size() == 3) result.back()[2] = event.primary[2];
    }
    return result;
}
void Near(Real value, Real target, Real se, Real modelTolerance, const std::string& label) {
    Check(std::abs(value - target) <= 6.0L * se + modelTolerance,
          label + " value=" + std::to_string(static_cast<double>(value)) +
          " target=" + std::to_string(static_cast<double>(target)) +
          " se=" + std::to_string(static_cast<double>(se)));
}
void WriteHeader(std::ostream& out) {
    out << "case,quantity,i,j,target_mean,mc_mean,mean_se,target_second,mc_second,second_se,mean_z,second_z\n";
}
void Row(std::ostream& out, const std::string& name, const std::string& quantity,
         int i, int j, Real targetMean, const One& sample, Real targetSecond) {
    const Real meanZ = sample.meanSE > 0 ? (sample.mean - targetMean) / sample.meanSE : 0;
    const Real secondZ = sample.varianceSE > 0 ? (sample.variance - targetSecond) / sample.varianceSE : 0;
    out << name << ',' << quantity << ',' << i << ',' << j << ','
        << static_cast<double>(targetMean) << ',' << static_cast<double>(sample.mean) << ','
        << static_cast<double>(sample.meanSE) << ',' << static_cast<double>(targetSecond) << ','
        << static_cast<double>(sample.variance) << ',' << static_cast<double>(sample.varianceSE) << ','
        << static_cast<double>(meanZ) << ',' << static_cast<double>(secondZ) << '\n';
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_event_ionization OUTPUT_DIR");
        const std::filesystem::path outDir(argv[1]);
        std::filesystem::create_directories(outDir);
        auto ar = GasPropertiesFactory::GetGas("Ar");
        auto xe = GasPropertiesFactory::GetGas("Xe");
        ar.attachmentCoeff = 0;
        xe.attachmentCoeff = 0;
        Check(ar.wValue == 26.4 && ar.fanoFactor == .16 && xe.wValue == 22. && xe.fanoFactor == .15,
              "approved Ar/Xe W/F");
        Check(IonizationModel::EventGaussianDomain(1000., .16), "domain lower mean boundary");
        Check(!IonizationModel::EventGaussianDomain(999.9, .16), "domain rejects low mean");
        Check(!IonizationModel::EventGaussianDomain(1000., .01), "domain rejects low F*mean");
        Check(!IonizationModel::EventGaussianDomain(1000., 100.), "domain rejects low mu/sigma");

        IonizationModel emptyModel(ar, 123);
        const auto empty = emptyModel.ComputeEventElectrons({}, {});
        Check(empty.primary.empty() && empty.totalPrimary == 0 && empty.totalSurviving == 0,
              "empty event has no draw/count");
        const auto zero = emptyModel.ComputeEventElectrons({0., 0., 0.}, {0., 1., 2.});
        Check(zero.primary.size() == 3 && zero.totalPrimary == 0 && zero.totalSurviving == 0 &&
              std::accumulate(zero.primary.begin(), zero.primary.end(), 0LL) == 0,
              "zero Eion/zero weights");
        Reject([&] { emptyModel.ComputeEventElectrons({1.}, {}); }, "size mismatch");
        Reject([&] { emptyModel.ComputeEventElectrons({-1.}, {0.}); }, "Eion");
        Reject([&] { emptyModel.ComputeEventElectrons({std::numeric_limits<double>::quiet_NaN()}, {0.}); }, "Eion");
        Reject([&] { emptyModel.ComputeEventElectrons({std::numeric_limits<double>::infinity()}, {0.}); }, "Eion");
        Reject([&] { emptyModel.ComputeEventElectrons({1.}, {-1.}); }, "drift");
        Reject([&] { emptyModel.ComputeEventElectrons({100.}, {0.}); }, "Gaussian domain");
        auto f0 = ar;
        f0.fanoFactor = 0.;
        IonizationModel f0Model(f0, 17);
        const auto f0Good = f0Model.ComputeEventElectrons({4. * ar.wValue, 6. * ar.wValue}, {0., 0.});
        Check(f0Good.totalPrimary == 10 && f0Good.totalSurviving == 10 &&
              f0Good.primary[0] + f0Good.primary[1] == 10, "F=0 exact integer mean and conservation");
        Reject([&] { f0Model.ComputeEventElectrons({1.5 * ar.wValue}, {0.}); }, "integer mean");
        Reject([&] { f0Model.ComputeEventElectrons({.5 * ar.wValue}, {0.}); }, "integer mean");

        const std::vector<double> fractions{.2, .3, .5};
        const double mean = 2000.;
        const auto weights = Weights(mean * ar.wValue, fractions);
        const std::vector<double> drift(3, 0.);
        IonizationModel first(ar, 98765), second(ar, 98765), different(ar, 98766);
        const auto a = first.ComputeEventElectrons(weights, drift);
        const auto b = second.ComputeEventElectrons(weights, drift);
        Check(a.primary == b.primary && a.surviving == b.surviving && a.totalPrimary == b.totalPrimary,
              "same seed reconstructs same event");
        Check(a.totalPrimary == std::accumulate(a.primary.begin(), a.primary.end(), 0LL),
              "event strict conservation");
        Check(a.surviving == a.primary, "Ar attachment=0 primary=surviving");
        bool nondegenerate = false;
        for (int i = 0; i < 32; ++i) {
            if (first.ComputeEventElectrons(weights, drift).totalPrimary !=
                different.ComputeEventElectrons(weights, drift).totalPrimary) nondegenerate = true;
        }
        Check(nondegenerate, "different seed nondegenerate sequence");
        IonizationModel isolatedA(ar, 444), isolatedB(ar, 444);
        std::mt19937 unrelated(991);
        for (int i = 0; i < 16; ++i) {
            unrelated();
            Check(isolatedA.ComputeEventElectrons(weights, drift).primary ==
                  isolatedB.ComputeEventElectrons(weights, drift).primary,
                  "private ionization stream isolated from unrelated engine");
        }
        for (int i = 0; i < 16; ++i) {
            IonizationModel oneSegment(ar, 112233 + i), manySegments(ar, 112233 + i);
            const auto one = oneSegment.ComputeEventElectrons({mean * ar.wValue}, {0.});
            const auto many = manySegments.ComputeEventElectrons(weights, drift);
            Check(one.totalPrimary == many.totalPrimary && one.totalSurviving == many.totalSurviving,
                  "fresh-seed first total N independent of artificial step segmentation");
        }
        const auto zeroWeight = isolatedA.ComputeEventElectrons({0., weights[0], 0., weights[1], weights[2]},
                                                                  {0., 0., 0., 0., 0.});
        Check(zeroWeight.primary[0] == 0 && zeroWeight.primary[2] == 0 &&
              zeroWeight.totalPrimary == std::accumulate(zeroWeight.primary.begin(), zeroWeight.primary.end(), 0LL),
              "zero-weight segments conserve and remain zero");

        // Unequal-weight local moments and covariance for the conditional multinomial.
        const auto samples = Samples(ar, fractions, mean, 24681357);
        const auto total = Summarize(samples, 0);
        // Rebuild a three-column local sample with total in column 0 and locals in 1/2/3.
        std::vector<Vec3> local;
        local.reserve(samples.size());
        // Samples() stores total, first and last for 3 weights; use a dedicated local sample below.
        const double totalEnergy = mean * ar.wValue;
        IonizationModel mcModel(ar, 24681357);
        for (int i = 0; i < kMc; ++i) {
            const auto e = mcModel.ComputeEventElectrons(weights, drift);
            local.push_back({static_cast<Real>(e.primary[0]), static_cast<Real>(e.primary[1]), static_cast<Real>(e.primary[2])});
        }
        const auto l0 = Summarize(local, 0), l1 = Summarize(local, 1), l2 = Summarize(local, 2);
        const Real mu = mean, F = ar.fanoFactor;
        const Real p0 = fractions[0], p1 = fractions[1], p2 = fractions[2];
        const Real targetVar = F * mu;
        Near(total.mean, mu, total.meanSE, mu * 1e-6, "total mean");
        Near(total.variance, targetVar, total.varianceSE, targetVar * .001, "total variance");
        const std::array<Real, 3> ps{p0, p1, p2};
        const std::array<One, 3> ls{l0, l1, l2};
        for (int i = 0; i < 3; ++i) {
            const Real targetMean = mu * ps[i];
            const Real targetLocalVar = mu * ps[i] + (F - 1) * mu * ps[i] * ps[i];
            Near(ls[i].mean, targetMean, ls[i].meanSE, targetMean * 1e-6, "local mean");
            Near(ls[i].variance, targetLocalVar, ls[i].varianceSE, targetLocalVar * .001 + 1e-6, "local variance");
        }
        const auto c01 = Covariance(local, 0, 1, l0.mean, l1.mean);
        const auto c02 = Covariance(local, 0, 2, l0.mean, l2.mean);
        const auto c12 = Covariance(local, 1, 2, l1.mean, l2.mean);
        const Real targetC01 = (F - 1) * mu * p0 * p1;
        const Real targetC02 = (F - 1) * mu * p0 * p2;
        const Real targetC12 = (F - 1) * mu * p1 * p2;
        Near(c01.covariance, targetC01, c01.covarianceSE, 1e-5, "covariance 01");
        Near(c02.covariance, targetC02, c02.covarianceSE, 1e-5, "covariance 02");
        Near(c12.covariance, targetC12, c12.covarianceSE, 1e-5, "covariance 12");

        // Fixed-weight regrouping: (0.2,0.3,0.5) vs (0.5,0.5), same total and seed.
        const std::vector<double> grouped{.5, .5};
        // Samples() stores total, first and last; construct grouped sums explicitly.
        std::vector<Vec3> ga, gb;
        ga.reserve(kMc); gb.reserve(kMc);
        IonizationModel ma(ar, 13579), mb(ar, 13579);
        const auto wa = Weights(totalEnergy, fractions), wb = Weights(totalEnergy, grouped);
        for (int i = 0; i < kMc; ++i) {
            const auto ea = ma.ComputeEventElectrons(wa, drift);
            const auto eb = mb.ComputeEventElectrons(wb, std::vector<double>(2, 0.));
            ga.push_back({static_cast<Real>(ea.primary[0] + ea.primary[1]), static_cast<Real>(ea.primary[2]), 0});
            gb.push_back({static_cast<Real>(eb.primary[0]), static_cast<Real>(eb.primary[1]), 0});
        }
        Check(ga.size() == gb.size(), "group sample sizes");
        const auto ga0 = Summarize(ga, 0), gb0 = Summarize(gb, 0);
        const Real groupedMean = mu * .5;
        const Real groupedVar = mu * .5 + (F - 1) * mu * .25;
        Near(ga0.mean, groupedMean, ga0.meanSE, groupedMean * 1e-6, "group A mean");
        Near(gb0.mean, groupedMean, gb0.meanSE, groupedMean * 1e-6, "group B mean");
        Near(ga0.variance, groupedVar, ga0.varianceSE, groupedVar * .001, "group A variance");
        Near(gb0.variance, groupedVar, gb0.varianceSE, groupedVar * .001, "group B variance");
        Near(ga0.mean, gb0.mean, std::sqrt(ga0.meanSE * ga0.meanSE + gb0.meanSE * gb0.meanSE), 1e-5, "group distribution mean equality");
        Near(ga0.variance, gb0.variance, std::sqrt(ga0.varianceSE * ga0.varianceSE + gb0.varianceSE * gb0.varianceSE), 1e-4, "group distribution variance equality");

        std::vector<std::pair<int, One>> splitResults;
        for (const int segments : {1, 2, 4, 16, 64}) {
            const std::vector<double> equal(segments, 1.0 / segments);
            const auto sample = Summarize(Samples(ar, equal, mean, 424242 + segments), 0);
            Near(sample.mean, mu, sample.meanSE, mu * 1e-6, "split total mean");
            Near(sample.variance, targetVar, sample.varianceSE, targetVar * .001, "split total variance");
            splitResults.push_back({segments, sample});
        }
        const auto xeTotal = Summarize(Samples(xe, fractions, mean, 97531), 0);
        Near(xeTotal.mean, mu, xeTotal.meanSE, mu * 1e-6, "Xe total mean");
        Near(xeTotal.variance, xe.fanoFactor * mu, xeTotal.varianceSE, xe.fanoFactor * mu * .001, "Xe total variance");

        // Attachment remains a single per-segment survival operation after event allocation.
        auto attaching = GasPropertiesFactory::GetGas("SF6");
        IonizationModel attachModel(attaching, 7788);
        const auto aw = Weights(2000. * attaching.wValue, {.25, .75});
        const auto attached = attachModel.ComputeEventElectrons(aw, {0., 1.e6});
        Check(attached.totalPrimary == std::accumulate(attached.primary.begin(), attached.primary.end(), 0LL),
              "attachment primary conservation");
        Check(attached.surviving[0] == attached.primary[0] && attached.surviving[1] == 0,
              "zero drift/no survival attachment semantics without double attenuation");
        Check(attached.totalSurviving == attached.surviving[0] + attached.surviving[1],
              "surviving total after attachment");

        std::ofstream moments(outDir / "event_moments.csv");
        std::ofstream groups(outDir / "event_group_moments.csv");
        std::ofstream splits(outDir / "event_split_moments.csv");
        std::ofstream meta(outDir / "metadata.txt");
        moments << std::setprecision(17) << std::scientific;
        groups << std::setprecision(17) << std::scientific;
        splits << std::setprecision(17) << std::scientific;
        WriteHeader(moments); WriteHeader(groups); WriteHeader(splits);
        Row(moments, "Ar_mu2000", "total", 0, 0, mu, total, targetVar);
        Row(moments, "Xe_mu2000", "total", 0, 0, mu, xeTotal, xe.fanoFactor * mu);
        for (int i = 0; i < 3; ++i)
            Row(moments, "Ar_mu2000", "local_variance", i, i, mu * ps[i], ls[i], mu * ps[i] + (F - 1) * mu * ps[i] * ps[i]);
        auto covRow = [&](int i, int j, Real target, const Two& c) {
            const Real z = c.covarianceSE > 0 ? (c.covariance - target) / c.covarianceSE : 0;
            moments << "Ar_mu2000,covariance," << i << ',' << j << ",0,0,0," << static_cast<double>(target)
                    << ',' << static_cast<double>(c.covariance) << ',' << static_cast<double>(c.covarianceSE)
                    << ",0," << static_cast<double>(z) << '\n';
        };
        covRow(0, 1, targetC01, c01);
        covRow(0, 2, targetC02, c02);
        covRow(1, 2, targetC12, c12);
        Row(groups, "regroup_A_(.2+.3)", "group", 0, 0, groupedMean, ga0, groupedVar);
        Row(groups, "regroup_B_(.5)", "group", 0, 0, groupedMean, gb0, groupedVar);
        for (const auto& entry : splitResults)
            Row(splits, "Ar_equal_split_" + std::to_string(entry.first), "total", 0, 0, mu, entry.second, targetVar);
        meta << "root_seed_examples=98765,24681357,13579\n"
             << "mc_events_per_case=" << kMc << "\n"
             << "mean_domain=mean>=1000,F*mean>=100,mean>=100*F\n"
             << "moment_tolerance=6 MC standard errors plus 0.1% variance model allowance in declared domain\n"
             << "compiler=" << __VERSION__ << "\n"
             << "checks=" << checks << "\n"
             << "production_algorithm=one event Gaussian-round/clamp total then conditional multinomial; attachment once per segment\n"
             << "note=statistical checks support the declared domain; low positive means and F=0 noninteger means are rejected\n";
        std::cout << "PASS: " << checks << " checks; event conservation, declared-domain moments, "
                     "local covariance, regrouping, boundaries, attachment and seed replay\n"
                  << "outputs=" << outDir << "\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
