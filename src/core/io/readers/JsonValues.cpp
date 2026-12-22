#include "JsonValues.h"

#include "Messages.h"

namespace mmp::program {

namespace {

std::vector<double> List(const Json & object, const char * key, std::size_t size) {
	const Json * list = Member(object, key);
	if (!list) return {};
	RequireSize(*list, size, key);
	return Numbers(*list).value_or(std::vector<double>());
}

} // namespace

void AddGradient(const Json & body, FrameRecord & frame) {
	const Json * rows = Member(body, "gradient");
	if (!rows) return;
	const std::size_t atoms = frame.geometry.Atoms();
	const auto gradient =
		Matrix(*rows, atoms, 3, "The gradient (for " + std::to_string(atoms) + " atoms)");
	if (gradient)
		frame.gradient = *gradient;
	else
		LogMessage("The gradient holds values that are not numbers and was skipped.");
}

void AddVibrations(const Json * hessianRows, const Json * analysis, const WinPrefs & prefs,
				   FrameRecord & frame) {
	const std::size_t atoms = frame.geometry.Atoms();
	std::optional<std::vector<double>> hessian;
	if (hessianRows)
		hessian = Matrix(*hessianRows, 3 * atoms, 3 * atoms,
						 "The Hessian (for " + std::to_string(atoms) + " atoms)");

	const Json * listed = analysis ? Member(*analysis, "frequencies_cm1") : nullptr;
	if (!listed) return;
	if (!listed->is_array()) throw Error("frequencies_cm1 is not a list.");
	const std::size_t modes = listed->size();
	if (const std::optional<double> stated = Number(Member(*analysis, "n_modes")))
		if (*stated != static_cast<double>(modes))
			throw Error(
				Format("n_modes is %.0f but frequencies_cm1 has %zu entries.", *stated, modes));
	FileFrequencies file;
	const auto wavenumbers = Numbers(*listed);
	file.reducedMasses = List(*analysis, "reduced_masses_amu", modes);
	file.irKmPerMol = List(*analysis, "ir_intensities_km_mol", modes);
	file.ramanActivities = List(*analysis, "raman_activities_A4_amu", modes);
	file.depolarizations = List(*analysis, "raman_depolarization_ratios", modes);
	if (!wavenumbers || !hessian) {
		LogMessage("Normal modes skipped: they need numeric frequencies and a Hessian.");
		return;
	}
	file.wavenumbers = *wavenumbers;
	frame.vibrations = MatchVibrations(frame.geometry, *hessian, file, prefs);
}

} // namespace mmp::program
