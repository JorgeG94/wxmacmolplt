#include "ProgramRunPlan.h"

#include <cstddef>

namespace mmp {
namespace {

/// A line longer than this is shown before its end has come.
const std::size_t kLongLine = 4096;

/// A file name that a program cannot take for an option.
std::string Argument(const std::string & name) {
	return !name.empty() && name[0] == '-' ? "./" + name : name;
}

/// The length of the UTF-8 sequence at text[at]: 0 for bytes that are none,
/// more than what is left for the start of one that is cut off.
std::size_t SequenceAt(const std::string & text, std::size_t at) {
	const auto byte = [&text](std::size_t i) { return static_cast<unsigned char>(text[i]); };
	const unsigned char first = byte(at);
	if (first < 0x80) return 1;
	std::size_t length = 0;
	// The range of the second byte excludes overlong forms and surrogates.
	unsigned char low = 0x80;
	unsigned char high = 0xBF;
	if (first >= 0xC2 && first <= 0xDF) {
		length = 2;
	} else if (first >= 0xE0 && first <= 0xEF) {
		length = 3;
		if (first == 0xE0) low = 0xA0;
		if (first == 0xED) high = 0x9F;
	} else if (first >= 0xF0 && first <= 0xF4) {
		length = 4;
		if (first == 0xF0) low = 0x90;
		if (first == 0xF4) high = 0x8F;
	} else {
		return 0;
	}
	for (std::size_t i = 1; i < length && at + i < text.size(); i++) {
		const unsigned char next = byte(at + i);
		if (next < (i == 1 ? low : 0x80) || next > (i == 1 ? high : 0xBF)) return 0;
	}
	return length;
}

} // namespace

RunPlan PlanProgramRun(InputProgram program, InputTask task, const std::string & executable,
					   const std::string & stem, const std::string & directory,
					   const ProgramInput::Properties & properties) {
	const bool optimizes = task == InputTask::Optimize || task == InputTask::OptimizeAndFrequencies;
	RunPlan plan;
	plan.directory = directory;
	// Programs built with gfortran otherwise keep their output to a pipe until
	// a buffer is full.
	plan.environment = {{"GFORTRAN_UNBUFFERED_PRECONNECTED", "y"}};
	if (program == InputProgram::Terco) {
		// The name the TOML file asks for; on the command line it also gets the
		// failure report of a run whose input file cannot be read.
		plan.result = stem + "_out.json";
		plan.arguments = {executable, Argument(stem + ".toml"), "--json", Argument(plan.result)};
		plan.outputs = {plan.result};
		if (optimizes) plan.outputs.push_back(stem + "_traj.xyz");
	} else {
		plan.result = "output_" + stem + ".json";
		plan.arguments = {executable, Argument(stem + ".json")};
		plan.outputs = {plan.result};
		if (optimizes) {
			plan.outputs.push_back("output_" + stem + "_optimization.json");
			plan.outputs.push_back("output_" + stem + "_trajectory.xyz");
		}
		// The names mqc_czt_bridge.f90 gives the orbitals of a bonding analysis.
		if (properties.bondingAnalysis) {
			if (properties.bondingMolden) plan.outputs.push_back("output_" + stem + "_quao.molden");
			if (properties.bondingCube)
				plan.outputs.push_back("output_" + stem + "_quao_orbitals.cube");
		}
	}
	return plan;
}

RunOutcome OutcomeOfExit(InputProgram program, int status) {
	if (status == 0) return RunOutcome::Succeeded;
	if (status == 2 && program == InputProgram::Terco) return RunOutcome::NotConverged;
	return RunOutcome::Failed;
}

std::string TakeProgramOutput(std::string & pending, bool atEnd) {
	std::size_t end = pending.size();
	if (!atEnd) {
		const std::size_t newline = pending.rfind('\n');
		const std::size_t lines = newline == std::string::npos ? 0 : newline + 1;
		if (pending.size() - lines <= kLongLine) end = lines;
	}
	std::string text;
	std::size_t at = 0;
	while (at < end) {
		const char byte = pending[at];
		const std::size_t length = SequenceAt(pending, at);
		if (length > pending.size() - at && !atEnd) break; // the rest is to come
		if (byte == '\r') {
			// CR LF is one line end, a CR alone (a progress line) ends one too.
			if (at + 1 == pending.size() && !atEnd) break;
			if (at + 1 == pending.size() || pending[at + 1] != '\n') text += '\n';
			at++;
		} else if (byte == '\0' || length == 0 || length > pending.size() - at) {
			text += "\xEF\xBF\xBD";
			at++;
		} else {
			text.append(pending, at, length);
			at += length;
		}
	}
	pending.erase(0, at);
	return text;
}

} // namespace mmp
