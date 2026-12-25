/*
 * How to run metalquicha or terco on the files of WriteProgramInput, what an
 * exit status means and how to show what the program prints. Pure functions;
 * starting and watching the process is the caller's.
 */
#ifndef MMP_PROGRAMRUNPLAN_H
#define MMP_PROGRAMRUNPLAN_H

#include "ProgramInput.h"

#include <string>
#include <utility>
#include <vector>

namespace mmp {

/// All strings are UTF-8.
struct RunPlan {
	/// The executable, then its arguments; for execution without a shell.
	std::vector<std::string> arguments;
	std::string directory; ///< the working directory, where the input files are
	std::string result;    ///< the file of directory to open afterwards
	/**
	 * Every file of directory that the run writes and reading the result takes,
	 * result first. One left by an earlier run must be removed before the
	 * start, so that it cannot be taken for this run's.
	 */
	std::vector<std::string> outputs;
	/// Variables to set for the program where the user has not.
	std::vector<std::pair<std::string, std::string>> environment;
};

/// @param stem and directory those the input files were written with.
/// @param properties those of the input, for the orbital files they ask for.
RunPlan PlanProgramRun(InputProgram program, InputTask task, const std::string & executable,
					   const std::string & stem, const std::string & directory,
					   const ProgramInput::Properties & properties = {});

enum class RunOutcome { Succeeded, NotConverged, Failed };

/// Of a program that ended by itself. Only terco tells a calculation that did
/// not converge (status 2) from a failure.
RunOutcome OutcomeOfExit(InputProgram program, int status);

/**
 * Takes the text that can be shown off the front of the bytes read from a
 * program: whole lines, or all of a line that has grown long. The result is
 * valid UTF-8 without NUL or CR; other bytes become U+FFFD.
 *
 * @param pending the bytes not yet shown; what is returned is removed.
 * @param atEnd nothing more will come: take everything.
 */
std::string TakeProgramOutput(std::string & pending, bool atEnd);

} // namespace mmp

#endif
