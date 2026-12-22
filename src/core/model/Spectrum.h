/*
 * Turns the data of SpectrumData.h into what is plotted: the UV-vis curve in
 * molar absorptivity and the lines and curve of an NMR spectrum.
 */

#ifndef SPECTRUM_H
#define SPECTRUM_H

#include "SpectrumData.h"

#include <vector>

namespace mmp {

inline constexpr double kWavenumbersPerEv = 8065.543937; ///< cm^-1 (CODATA 2018)
inline constexpr double kEvNanometres = 1239.841984;     ///< eV * nm (CODATA 2018)
/// Shieldings of one element closer than this (ppm) are one line.
inline constexpr double kSameShieldingPpm = 0.01;
/// A state with a smaller oscillator strength is dark: no band can be seen.
inline constexpr double kDarkStrength = 1.0e-6;

struct PlotPoint {
	double x;
	double y;
};

struct PlotRange {
	double from;
	double to;
};

/// The wavelength of a photon; 0 for an energy that is not positive.
double ElectronVoltsToNanometres(double energy);
/// The photon energy of a wavelength; 0 for one that is not positive.
double NanometresToElectronVolts(double wavelength);

/**
 * The height of the absorption band of one state, L/(mol cm): a Gaussian in
 * energy of the given full width at half maximum (eV) whose integral over the
 * wavenumber is f / 4.319e-9. 0 when f or the width is not positive.
 */
double PeakAbsorptivity(double oscillatorStrength, double fwhm);

/// Molar absorptivity at a photon energy (eV), L/(mol cm): the sum of the bands
/// of the states with positive energy and strength.
double MolarAbsorptivity(const std::vector<ElectronicState> & states, double energy, double fwhm);

enum class EnergyAxis { ElectronVolts, Nanometres };

/**
 * The energies (eV) to plot: three widths beyond the outermost states that are
 * not dark, or beyond all states when every one is dark; from is kept above
 * half the lowest of them. {0, 0} without a state of positive energy.
 */
PlotRange AbsorptionRange(const std::vector<ElectronicState> & states, double fwhm);

/**
 * The absorption curve over AbsorptionRange, x ascending in the unit of the
 * axis. The nm axis is a change of the abscissa only: the absorptivity is not
 * rescaled. The bands' maxima are among the points. Empty without a state to show.
 *
 * @param points how many equally spaced points, at least 2.
 */
std::vector<PlotPoint> AbsorptionCurve(const std::vector<ElectronicState> & states, double fwhm,
									   EnergyAxis axis, int points);

/// One line of an NMR spectrum: the nuclei of an element with the same shielding.
struct NmrLine {
	double shielding;        ///< mean of the atoms', ppm
	std::vector<long> atoms; ///< counted from 0, ascending; the intensity is their number
};

/**
 * The lines of one element, by ascending shielding. Atoms belong to the same
 * line while their shieldings are within tolerance of the lowest of that line.
 *
 * @param elements the atomic number of each atom; nothing is returned unless it
 *        is as long as shieldings.
 */
std::vector<NmrLine> NmrLines(const std::vector<NmrShielding> & shieldings,
							  const std::vector<int> & elements, int element,
							  double tolerance = kSameShieldingPpm);

/// delta = reference - shielding, ppm. The reference is the shielding of the
/// same element in the standard, computed with the same method and basis.
double ChemicalShift(double reference, double shielding);

/**
 * The sum of Lorentzians of the given full width at half maximum, one per
 * stick with the stick's height as its maximum, over equally spaced points
 * from range.from to range.to and at the sticks inside it. Empty when the width or
 * the range is not positive or there are fewer than 2 points.
 */
std::vector<PlotPoint> LorentzianCurve(const std::vector<PlotPoint> & sticks, double fwhm,
									   PlotRange range, int points);

} // namespace mmp

#endif
