#include "EnergyMinimizer.h"

#include "UniversalForceField.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <deque>
#include <random>
#include <stdexcept>
#include <utility>

namespace mmp {

namespace {

/// How many of the last steps BFGS remembers.
constexpr std::size_t kMemory = 10;
/// The farthest an atom moves in one step, Angstrom.
constexpr double kLongestMove = 0.2;
/// How far each coordinate is shaken at most, Angstrom.
constexpr double kShake = 0.05;
/// A shaken structure must get this much lower to count as another one, kcal/mol.
constexpr double kLower = 0.01;
/// How often a structure that got lower is shaken again.
constexpr int kMostShakes = 5;

double Dot(const std::vector<double> & a, const std::vector<double> & b) {
	double sum = 0.0;
	for (std::size_t i = 0; i < a.size(); i++) sum += a[i] * b[i];
	return sum;
}

double LargestComponent(const std::vector<double> & v) {
	double largest = 0.0;
	for (double value : v) largest = std::max(largest, std::fabs(value));
	return largest;
}

double LongestMove(const std::vector<double> & v) {
	double longest = 0.0;
	for (std::size_t i = 0; i + 2 < v.size(); i += 3)
		longest = std::max(longest, v[i] * v[i] + v[i + 1] * v[i + 1] + v[i + 2] * v[i + 2]);
	return std::sqrt(longest);
}

struct Point {
	std::vector<double> x;
	double energy;
	std::vector<double> gradient;
};

Point PointAt(const UniversalForceField & field, std::vector<double> x) {
	UniversalForceField::Evaluation evaluation = field.Evaluate(x);
	return {std::move(x), evaluation.energy.Total(), std::move(evaluation.gradient)};
}

/// The last steps and what they did to the gradient, which stand for the second derivatives.
class History {
public:
	void Clear() { steps_.clear(); }
	bool Empty() const { return steps_.empty(); }

	void Add(const Point & from, const Point & to) {
		Step step;
		for (std::size_t i = 0; i < from.x.size(); i++) {
			step.move.push_back(to.x[i] - from.x[i]);
			step.change.push_back(to.gradient[i] - from.gradient[i]);
		}
		step.curvature = Dot(step.move, step.change);
		// Where the energy curves down the step says nothing about a minimum.
		if (!(step.curvature > 1.0e-10 * Dot(step.change, step.change))) return;
		steps_.push_back(std::move(step));
		if (steps_.size() > kMemory) steps_.pop_front();
	}

	/// Where the minimum should be, seen from a point of this gradient; without a
	/// history, simply downhill.
	std::vector<double> Direction(const std::vector<double> & gradient) const {
		std::vector<double> d = gradient;
		std::vector<double> weights(steps_.size());
		for (std::size_t k = steps_.size(); k-- > 0;) {
			weights[k] = Dot(steps_[k].move, d) / steps_[k].curvature;
			for (std::size_t i = 0; i < d.size(); i++) d[i] -= weights[k] * steps_[k].change[i];
		}
		if (!steps_.empty()) {
			const Step & last = steps_.back();
			const double scale = last.curvature / Dot(last.change, last.change);
			for (double & value : d) value *= scale;
		}
		for (std::size_t k = 0; k < steps_.size(); k++) {
			const double weight = weights[k] - Dot(steps_[k].change, d) / steps_[k].curvature;
			for (std::size_t i = 0; i < d.size(); i++) d[i] += weight * steps_[k].move[i];
		}
		for (double & value : d) value = -value;
		return d;
	}

private:
	struct Step {
		std::vector<double> move, change;
		double curvature;
	};
	std::deque<Step> steps_;
};

/// Goes along direction as far as the energy falls enough for the slope there, at most one
/// whole direction. False, with point unchanged, when it does not fall at all.
bool StepAlong(const UniversalForceField & field, const std::vector<double> & direction,
			   Point & point) {
	const double slope = Dot(direction, point.gradient);
	if (!(slope < 0.0)) return false;
	const double longest = LongestMove(direction);
	double part = longest > kLongestMove ? kLongestMove / longest : 1.0;
	for (; part * longest > 1.0e-10; part *= 0.5) {
		std::vector<double> x = point.x;
		for (std::size_t i = 0; i < x.size(); i++) x[i] += part * direction[i];
		Point next = PointAt(field, std::move(x));
		if (next.energy < point.energy && next.energy <= point.energy + 1.0e-4 * part * slope) {
			point = std::move(next);
			return true;
		}
	}
	return false;
}

/// To the minimum next to point; steps counts on from its value.
MinimizerOutcome Relax(const UniversalForceField & field, const MinimizerOptions & options,
					   Point & point, int & steps) {
	History history;
	while (LargestComponent(point.gradient) > options.gradientTolerance) {
		if (steps >= options.maxSteps) return MinimizerOutcome::StepLimit;
		if (options.proceed && !options.proceed(steps, point.energy))
			return MinimizerOutcome::Cancelled;
		const Point before = point;
		if (!StepAlong(field, history.Direction(point.gradient), point)) {
			if (history.Empty()) return MinimizerOutcome::Stalled;
			history.Clear(); // it may mislead; try plain downhill
			continue;
		}
		history.Add(before, point);
		steps++;
	}
	return MinimizerOutcome::Converged;
}

/// Each coordinate a little off. The generator's numbers are the same on every platform,
/// which those of the standard distributions are not.
std::vector<double> Shaken(std::vector<double> x, std::mt19937 & generator) {
	const double range = static_cast<double>(std::mt19937::max());
	for (double & value : x) value += kShake * (2.0 * (generator() / range) - 1.0);
	return x;
}

} // namespace

Minimization MinimizeEnergy(const UniversalForceField & field, const std::vector<double> & start,
							const MinimizerOptions & options) {
	if (!(options.gradientTolerance > 0.0))
		throw std::invalid_argument("MinimizeEnergy: the tolerance must be positive");
	if (!std::all_of(start.begin(), start.end(), [](double value) { return std::isfinite(value); }))
		throw std::invalid_argument("MinimizeEnergy: a coordinate is not finite");

	Point best = PointAt(field, start);
	const double startEnergy = best.energy;
	int steps = 0;
	MinimizerOutcome outcome = Relax(field, options, best, steps);

	std::mt19937 generator; // the default seed, for the same result every time
	for (int i = 0; i < kMostShakes && outcome == MinimizerOutcome::Converged; i++) {
		Point other = PointAt(field, Shaken(best.x, generator));
		const MinimizerOutcome again = Relax(field, options, other, steps);
		const bool lower = other.energy < best.energy - kLower;
		if (lower) best = std::move(other);
		// Unless it is lower, what became of the shaken structure does not matter: best is
		// still the converged one.
		if (lower || again == MinimizerOutcome::Cancelled) outcome = again;
		if (!lower) break;
	}
	return {outcome, std::move(best.x), startEnergy, best.energy, steps};
}

} // namespace mmp
