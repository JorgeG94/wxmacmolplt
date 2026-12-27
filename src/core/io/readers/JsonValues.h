/*
 * Checked access to parsed JSON, private to the readers of program output.
 * json-fortran, which metalquicha and terco write with, puts NaN and Infinity in
 * strings, so a value that is not a number counts as absent.
 */

#ifndef JSONVALUES_H
#define JSONVALUES_H

#include "ProgramData.h"
#include "StringFormat.h"

#include <nlohmann/json.hpp>

#include <cmath>

namespace mmp::program {

using Json = nlohmann::json;

/// The member of an object, or NULL if json is no object or lacks it.
inline const Json * Member(const Json & json, const char * key) {
	if (!json.is_object()) return nullptr;
	const auto found = json.find(key);
	return found == json.end() ? nullptr : &*found;
}

inline std::optional<double> Number(const Json * value) {
	if (!value || !value->is_number()) return std::nullopt;
	const double number = value->get<double>();
	return std::isfinite(number) ? std::optional<double>(number) : std::nullopt;
}

inline std::string Text(const Json * value) {
	return value && value->is_string() ? value->get<std::string>() : std::string();
}

/// The elements of a list of numbers; nothing if one of them is not a number.
/// The caller has checked that list is an array and how long it has to be.
inline std::optional<std::vector<double>> Numbers(const Json & list) {
	std::vector<double> result;
	result.reserve(list.size());
	for (const Json & item : list) {
		const std::optional<double> number = Number(&item);
		if (!number) return std::nullopt;
		result.push_back(*number);
	}
	return result;
}

/// Throws unless list is an array of expected entries. @param what names it.
inline void RequireSize(const Json & list, std::size_t expected, const std::string & what) {
	if (!list.is_array()) throw Error(what + " is not a list.");
	if (list.size() != expected)
		throw Error(Format("%s has %zu entries where %zu are expected.", what.c_str(), list.size(),
						   expected));
}

/**
 * A list of rows of columns numbers each (a gradient, a Hessian), flattened.
 * Throws if the counts are wrong; nothing if a value is not a number.
 */
inline std::optional<std::vector<double>> Matrix(const Json & rows, std::size_t count,
												 std::size_t columns, const std::string & what) {
	RequireSize(rows, count, what);
	std::vector<double> result;
	bool numeric = true;
	for (const Json & row : rows) {
		RequireSize(row, columns, what + " row");
		const std::optional<std::vector<double>> values = Numbers(row);
		if (values)
			result.insert(result.end(), values->begin(), values->end());
		else
			numeric = false;
	}
	if (!numeric) return std::nullopt;
	return result;
}

inline Json ParseJson(const std::string & text, const std::string & name) {
	try {
		return Json::parse(text);
	} catch (const Json::exception & e) {
		throw Error(name + " is not valid JSON: " + e.what());
	}
}

/// Takes body's "gradient" (one row per atom of the frame), if it has one.
void AddGradient(const Json & body, FrameRecord & frame);

/**
 * Normal modes from a Hessian (3N rows) and a frequency analysis with
 * "frequencies_cm1" and its companion lists; either may be NULL.
 */
void AddVibrations(const Json * hessianRows, const Json * analysis, const WinPrefs & prefs,
				   FrameRecord & frame);

/// The format name of a GAMESS results file.
inline constexpr const char * kGamessResultsName = "gamess-results";
bool IsGamessResults(const Json & root);

} // namespace mmp::program

#endif
