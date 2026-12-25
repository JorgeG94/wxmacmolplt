#include "GeometryCleanup.h"

#include "Frame.h"
#include "UniversalForceField.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>

namespace mmp {

bool CanCleanUpGeometry(const ::Frame & frame) {
	if (frame.GetNumAtoms() < 2) return false;
	if (frame.GetFrequencies() || !frame.GetOrbitalSetVector().empty() ||
		frame.GetNumSurfaces() > 0 || frame.HasGradientData() || !frame.GetSpectrumData().Empty())
		return false;
	const std::vector<mpAtom> & atoms = frame.GetAtoms();
	return std::none_of(atoms.begin(), atoms.end(), [](const mpAtom & atom) {
		return atom.IsEffectiveFragment() || atom.IsSIMOMMAtom();
	});
}

Minimization CleanUpGeometry(const ::Frame & frame, const MinimizerOptions & options) {
	const UniversalForceField field(frame);
	std::vector<double> coordinates;
	for (const mpAtom & atom : frame.GetAtoms())
		coordinates.insert(coordinates.end(), {atom.Position.x, atom.Position.y, atom.Position.z});
	return MinimizeEnergy(field, coordinates, options);
}

void SetCoordinates(::Frame & frame, const std::vector<double> & coordinates) {
	const std::size_t count = static_cast<std::size_t>(frame.GetNumAtoms());
	if (coordinates.size() != 3 * count)
		throw std::invalid_argument("SetCoordinates: three coordinates per atom are needed");
	for (std::size_t i = 0; i < count; i++)
		frame.SetAtomPosition(static_cast<long>(i),
							  CPoint3D(static_cast<float>(coordinates[3 * i]),
									   static_cast<float>(coordinates[3 * i + 1]),
									   static_cast<float>(coordinates[3 * i + 2])));
}

} // namespace mmp
