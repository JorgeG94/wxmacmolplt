#include "Spectrum.h"

#include <algorithm>
#include <cmath>

namespace mmp {

namespace {

/// eps = kAbsorptivity * f / sigma * exp(-((nu - nu0) / sigma)^2), with nu and
/// sigma in cm^-1.
const double kAbsorptivity = 1.3062974e8;

/// The half width at 1/e of the Gaussian, cm^-1.
double GaussianSigma(double fwhm) {
	return fwhm * kWavenumbersPerEv / (2.0 * std::sqrt(std::log(2.0)));
}

/// count equally spaced values from range.from to range.to, and extra, sorted.
std::vector<double> Samples(PlotRange range, int count, const std::vector<double> & extra) {
	std::vector<double> x;
	x.reserve(static_cast<std::size_t>(count) + extra.size());
	const double step = (range.to - range.from) / (count - 1);
	for (int i = 0; i < count; i++) x.push_back(range.from + i * step);
	for (double value : extra)
		if (value >= range.from && value <= range.to) x.push_back(value);
	std::sort(x.begin(), x.end());
	return x;
}

} // namespace

double ElectronVoltsToNanometres(double energy) {
	return energy > 0.0 ? kEvNanometres / energy : 0.0;
}

double NanometresToElectronVolts(double wavelength) {
	return wavelength > 0.0 ? kEvNanometres / wavelength : 0.0;
}

double PeakAbsorptivity(double oscillatorStrength, double fwhm) {
	if (!(oscillatorStrength > 0.0) || !(fwhm > 0.0)) return 0.0;
	return kAbsorptivity * oscillatorStrength / GaussianSigma(fwhm);
}

double MolarAbsorptivity(const std::vector<ElectronicState> & states, double energy, double fwhm) {
	if (!(fwhm > 0.0)) return 0.0;
	double sum = 0.0;
	for (const ElectronicState & state : states) {
		if (!(state.energyEv > 0.0)) continue;
		const double distance = (energy - state.energyEv) * kWavenumbersPerEv / GaussianSigma(fwhm);
		sum += PeakAbsorptivity(state.oscillatorStrength, fwhm) * std::exp(-distance * distance);
	}
	return sum;
}

PlotRange AbsorptionRange(const std::vector<ElectronicState> & states, double fwhm) {
	const bool anyBright =
		std::any_of(states.begin(), states.end(), [](const ElectronicState & state) {
			return state.energyEv > 0.0 && state.oscillatorStrength >= kDarkStrength;
		});
	double lowest = 0.0, highest = 0.0;
	for (const ElectronicState & state : states) {
		if (!(state.energyEv > 0.0)) continue;
		if (anyBright && !(state.oscillatorStrength >= kDarkStrength)) continue;
		lowest = lowest > 0.0 ? std::min(lowest, state.energyEv) : state.energyEv;
		highest = std::max(highest, state.energyEv);
	}
	if (!(highest > 0.0) || !(fwhm > 0.0)) return {0.0, 0.0};
	return {std::max(lowest - 3.0 * fwhm, 0.5 * lowest), highest + 3.0 * fwhm};
}

std::vector<PlotPoint> AbsorptionCurve(const std::vector<ElectronicState> & states, double fwhm,
									   EnergyAxis axis, int points) {
	const PlotRange energies = AbsorptionRange(states, fwhm);
	if (!(energies.to > energies.from) || points < 2) return {};
	const bool nanometres = axis == EnergyAxis::Nanometres;
	auto abscissa = [nanometres](double energy) {
		return nanometres ? ElectronVoltsToNanometres(energy) : energy;
	};
	// Equal steps in the unit that is plotted, so that the curve is smooth there.
	const PlotRange range =
		nanometres ? PlotRange{abscissa(energies.to), abscissa(energies.from)} : energies;
	std::vector<double> maxima;
	for (const ElectronicState & state : states)
		if (state.energyEv > 0.0 && state.oscillatorStrength > 0.0)
			maxima.push_back(abscissa(state.energyEv));
	std::vector<PlotPoint> curve;
	for (double x : Samples(range, points, maxima)) {
		const double energy = nanometres ? NanometresToElectronVolts(x) : x;
		curve.push_back({x, MolarAbsorptivity(states, energy, fwhm)});
	}
	return curve;
}

std::vector<NmrLine> NmrLines(const std::vector<NmrShielding> & shieldings,
							  const std::vector<int> & elements, int element, double tolerance) {
	if (shieldings.size() != elements.size()) return {};
	std::vector<long> atoms;
	for (std::size_t i = 0; i < elements.size(); i++)
		if (elements[i] == element) atoms.push_back(static_cast<long>(i));
	auto value = [&shieldings](long atom) {
		return shieldings[static_cast<std::size_t>(atom)].isotropic;
	};
	std::stable_sort(atoms.begin(), atoms.end(),
					 [&value](long a, long b) { return value(a) < value(b); });

	std::vector<NmrLine> lines;
	double lowest = 0.0;
	for (long atom : atoms) {
		if (lines.empty() || value(atom) - lowest > tolerance) {
			lines.push_back({0.0, {}});
			lowest = value(atom);
		}
		lines.back().atoms.push_back(atom);
	}
	for (NmrLine & line : lines) {
		std::sort(line.atoms.begin(), line.atoms.end());
		for (long atom : line.atoms) line.shielding += value(atom);
		line.shielding /= static_cast<double>(line.atoms.size());
	}
	return lines;
}

double ChemicalShift(double reference, double shielding) { return reference - shielding; }

std::vector<PlotPoint> LorentzianCurve(const std::vector<PlotPoint> & sticks, double fwhm,
									   PlotRange range, int points) {
	if (!(fwhm > 0.0) || !(range.to > range.from) || points < 2) return {};
	std::vector<double> maxima;
	for (const PlotPoint & stick : sticks) maxima.push_back(stick.x);
	const double half = 0.5 * fwhm;
	std::vector<PlotPoint> curve;
	for (double x : Samples(range, points, maxima)) {
		double y = 0.0;
		for (const PlotPoint & stick : sticks)
			y += stick.y * half * half / ((x - stick.x) * (x - stick.x) + half * half);
		curve.push_back({x, y});
	}
	return curve;
}

} // namespace mmp
