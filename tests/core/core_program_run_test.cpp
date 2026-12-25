/*
 * ProgramRunPlan.h: the arguments and files of a run, paths that a shell would
 * split, every exit status and the text of a program's output.
 */

#include "ProgramRunPlan.h"

#include <cstdio>
#include <string>
#include <vector>

using namespace mmp;

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

using Names = std::vector<std::string>;

const std::string kBad = "\xEF\xBF\xBD"; // U+FFFD

/// All of the output of one that ends after it.
std::string Whole(std::string bytes) { return TakeProgramOutput(bytes, true); }

void Plans() {
	const std::string program = "/opt/my programs/it's \"mqc\"";
	const std::string stem = "water \"$HOME\" it's; rm -rf";
	const std::string directory = "/tmp/a dir/with 'quotes'";

	RunPlan plan =
		PlanProgramRun(InputProgram::Metalquicha, InputTask::Energy, program, stem, directory);
	// Each argument as it is: nothing is quoted, nothing is split.
	CHECK((plan.arguments == Names{program, stem + ".json"}));
	CHECK(plan.directory == directory);
	CHECK(plan.result == "output_" + stem + ".json");
	CHECK(plan.outputs == Names{plan.result});
	CHECK(plan.environment.size() == 1);
	CHECK(plan.environment[0].first == "GFORTRAN_UNBUFFERED_PRECONNECTED");

	for (InputTask task : {InputTask::Optimize, InputTask::OptimizeAndFrequencies}) {
		plan = PlanProgramRun(InputProgram::Metalquicha, task, program, "w", directory);
		CHECK((plan.outputs ==
			   Names{"output_w.json", "output_w_optimization.json", "output_w_trajectory.xyz"}));
	}

	// The orbital files of a bonding analysis; an old one must not be taken for
	// this run's.
	ProgramInput::Properties orbitals;
	orbitals.bondingMolden = true;
	orbitals.bondingCube = true;
	plan = PlanProgramRun(InputProgram::Metalquicha, InputTask::Energy, program, "w", directory,
						  orbitals);
	CHECK(plan.outputs == Names{"output_w.json"}); // no analysis, no files
	orbitals.bondingAnalysis = true;
	plan = PlanProgramRun(InputProgram::Metalquicha, InputTask::Energy, program, "w", directory,
						  orbitals);
	CHECK((plan.outputs ==
		   Names{"output_w.json", "output_w_quao.molden", "output_w_quao_orbitals.cube"}));
	orbitals.bondingCube = false;
	plan = PlanProgramRun(InputProgram::Metalquicha, InputTask::Gradient, program, "w", directory,
						  orbitals);
	CHECK((plan.outputs == Names{"output_w.json", "output_w_quao.molden"}));
	plan =
		PlanProgramRun(InputProgram::Terco, InputTask::Energy, program, "w", directory, orbitals);
	CHECK(plan.outputs == Names{"w_out.json"});

	plan = PlanProgramRun(InputProgram::Terco, InputTask::Frequencies, program, stem, directory);
	CHECK((plan.arguments == Names{program, stem + ".toml", "--json", stem + "_out.json"}));
	CHECK(plan.result == stem + "_out.json");
	CHECK(plan.outputs == Names{plan.result});

	plan = PlanProgramRun(InputProgram::Terco, InputTask::Optimize, program, "w", directory);
	CHECK((plan.outputs == Names{"w_out.json", "w_traj.xyz"}));

	// Not to be taken for options.
	plan = PlanProgramRun(InputProgram::Terco, InputTask::Energy, program, "-w", directory);
	CHECK((plan.arguments == Names{program, "./-w.toml", "--json", "./-w_out.json"}));
	CHECK(plan.result == "-w_out.json");
	plan = PlanProgramRun(InputProgram::Metalquicha, InputTask::Energy, program, "-w", directory);
	CHECK((plan.arguments == Names{program, "./-w.json"}));
}

void Outcomes() {
	for (InputProgram program : {InputProgram::Metalquicha, InputProgram::Terco}) {
		CHECK(OutcomeOfExit(program, 0) == RunOutcome::Succeeded);
		for (int status : {-1, 1, 3, 126, 127, 134, 137, 139, 143, 255})
			CHECK(OutcomeOfExit(program, status) == RunOutcome::Failed);
	}
	CHECK(OutcomeOfExit(InputProgram::Terco, 2) == RunOutcome::NotConverged);
	CHECK(OutcomeOfExit(InputProgram::Metalquicha, 2) == RunOutcome::Failed);
}

void Output() {
	// Whole lines only while the program runs; the rest at its end.
	std::string pending = "one\ntwo\nthr";
	CHECK(TakeProgramOutput(pending, false) == "one\ntwo\n");
	CHECK(pending == "thr");
	CHECK(TakeProgramOutput(pending, false).empty());
	pending += "ee";
	CHECK(TakeProgramOutput(pending, true) == "three");
	CHECK(pending.empty());

	CHECK(Whole("a\r\nb\rc\r") == "a\nb\nc\n");
	pending = "a\n\r";
	CHECK(TakeProgramOutput(pending, false) == "a\n");

	const std::string valid = "\xC3\xA9 \xE2\x82\xAC \xF0\x9F\x98\x80\n";
	CHECK(Whole(valid) == valid);
	CHECK(Whole(std::string("a\0b", 3)) == "a" + kBad + "b");
	CHECK(Whole("a\xFF"
				"b") == "a" + kBad + "b");
	CHECK(Whole("\x80") == kBad);
	CHECK(Whole("\xC0\xAF") == kBad + kBad);            // overlong
	CHECK(Whole("\xED\xA0\x80") == kBad + kBad + kBad); // a surrogate
	CHECK(Whole("\xC3(") == kBad + "(");                // no second byte
	CHECK(Whole("x\xE2\x82") == "x" + kBad + kBad);     // cut off at the end

	// A long line is shown before its end, without cutting a character.
	pending = std::string(5000, 'x') + "\xE2\x82";
	CHECK(TakeProgramOutput(pending, false) == std::string(5000, 'x'));
	CHECK(pending == "\xE2\x82");
	pending += "\xAC\n";
	CHECK(TakeProgramOutput(pending, false) == "\xE2\x82\xAC\n");
}

} // namespace

int main() {
	Plans();
	Outcomes();
	Output();
	std::printf("%s (%d failures)\n", failures ? "FAILED" : "passed", failures);
	return failures ? 1 : 0;
}
