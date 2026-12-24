#include "programrunner.h"

#include <wx/process.h>
#include <wx/utils.h>

#include <utility>

#ifndef __WXMSW__
#include <sys/types.h>
#include <sys/wait.h>
#include <signal.h>
#include <unistd.h>
#endif

namespace {

const int kPollMilliseconds = 100;
/// How long a stopped program has before it is forced.
const int kForceMilliseconds = 3000;
/// The same when its window goes, with the user waiting.
const int kKillMilliseconds = 1500;
/// Read in one go, so that a program that prints without end leaves the GUI alive.
const std::size_t kReadPerPoll = 256 * 1024;
const std::size_t kReadAtEnd = 8 * 1024 * 1024;

/// Signals the program and, on Unix, everything in its group.
void Signal(long pid, wxSignal signal) {
	// A child that has not yet made its group is signalled by itself.
	if (wxProcess::Kill(static_cast<int>(pid), signal, wxKILL_CHILDREN) != 0)
		wxProcess::Kill(static_cast<int>(pid), signal, wxKILL_NOCHILDREN);
}

/// Whether anything of the group is left, after the program itself has ended.
bool GroupLeft(long pid) {
#ifdef __WXMSW__
	wxUnusedVar(pid);
	return false;
#else
	return kill(-static_cast<pid_t>(pid), 0) == 0;
#endif
}

/// Waits for the program to end without collecting it, which wx does.
void AwaitEnd(long pid, int milliseconds) {
	for (int waited = 0; waited < milliseconds; waited += 20) {
#ifdef __WXMSW__
		if (!wxProcess::Exists(static_cast<int>(pid))) return;
#else
		siginfo_t info = {};
		if (waitid(P_PID, static_cast<id_t>(pid), &info, WEXITED | WNOHANG | WNOWAIT) != 0 ||
			info.si_pid != 0)
			return;
#endif
		wxMilliSleep(20);
	}
}

void Read(wxInputStream * stream, std::string & into, std::size_t limit) {
	char buffer[4096];
	std::size_t read = 0;
	while (stream && read < limit && stream->CanRead()) {
		stream->Read(buffer, sizeof(buffer));
		const std::size_t count = stream->LastRead();
		if (count == 0) break;
		into.append(buffer, count);
		read += count;
	}
}

} // namespace

class ProgramRunner::Process : public wxProcess {
public:
	explicit Process(ProgramRunner * owner) : owner_(owner) { Redirect(); }
	/// From now on the object deletes itself when the program has ended.
	void Detach() { owner_ = nullptr; }
	void OnTerminate(int, int status) override {
		if (owner_)
			owner_->Terminated(status); // deletes this
		else
			delete this;
	}

private:
	ProgramRunner * owner_;
};

ProgramRunner::ProgramRunner(Output output, Finished finished)
	: output_(std::move(output)), finished_(std::move(finished)), poll_(this), force_(this) {
	Bind(wxEVT_TIMER, &ProgramRunner::OnPoll, this, poll_.GetId());
	Bind(wxEVT_TIMER, &ProgramRunner::OnForce, this, force_.GetId());
}

ProgramRunner::~ProgramRunner() { Kill(); }

bool ProgramRunner::Start(const mmp::RunPlan & plan) {
	if (Running() || plan.arguments.empty()) return false;

	std::vector<wxString> arguments;
	for (const std::string & argument : plan.arguments)
		arguments.push_back(wxString::FromUTF8(argument.c_str()));
	std::vector<const wchar_t *> argv;
	std::vector<std::wstring> wide;
	for (const wxString & argument : arguments) wide.push_back(argument.ToStdWstring());
	for (const std::wstring & argument : wide) argv.push_back(argument.c_str());
	argv.push_back(nullptr);

	wxExecuteEnv environment;
	environment.cwd = wxString::FromUTF8(plan.directory.c_str());
	wxGetEnvMap(&environment.env);
	for (const auto & variable : plan.environment)
		environment.env.insert({wxString::FromUTF8(variable.first.c_str()),
								wxString::FromUTF8(variable.second.c_str())});

	auto * process = new Process(this); // deleted in Terminated() or by itself
	const long pid =
		wxExecute(argv.data(), wxEXEC_ASYNC | wxEXEC_MAKE_GROUP_LEADER, process, &environment);
	if (pid <= 0) {
		delete process;
		return false;
	}
	process->CloseOutput(); // nothing to read from us
	process_ = process;
	pid_ = pid;
	stopping_ = false;
	outPending_.clear();
	errorPending_.clear();
	poll_.Start(kPollMilliseconds);
	return true;
}

void ProgramRunner::Stop() {
	if (!Running() || stopping_) return;
	stopping_ = true;
	Signal(pid_, wxSIGTERM);
	force_.StartOnce(kForceMilliseconds);
}

void ProgramRunner::Kill() {
	if (!Running()) return;
	if (process_) {
		Signal(pid_, wxSIGTERM);
		AwaitEnd(pid_, kKillMilliseconds);
		process_->Detach();
		process_ = nullptr;
	}
	// The program is not yet collected or has left others in its group, so the
	// number is still this group's.
	Signal(pid_, wxSIGKILL);
	Forget();
}

void ProgramRunner::Drain(std::size_t limit) {
	if (!process_) return;
	Read(process_->GetInputStream(), outPending_, limit);
	Read(process_->GetErrorStream(), errorPending_, limit);
}

void ProgramRunner::Show(std::string & pending, bool atEnd) {
	const std::string text = mmp::TakeProgramOutput(pending, atEnd);
	if (!text.empty()) output_(wxString::FromUTF8(text.data(), text.size()));
}

void ProgramRunner::Terminated(int status) {
	Drain(kReadAtEnd);
	delete process_;
	process_ = nullptr;
	status_ = status;
	Show(outPending_, true);
	Show(errorPending_, true);
	// A stopped program's children get the rest of the time to end.
	if (!stopping_ || !GroupLeft(pid_)) Finish();
}

void ProgramRunner::Finish() {
	const bool stopped = stopping_;
	Forget();
	finished_(status_, stopped);
}

void ProgramRunner::Forget() {
	poll_.Stop();
	force_.Stop();
	pid_ = 0;
	stopping_ = false;
}

void ProgramRunner::OnPoll(wxTimerEvent & WXUNUSED(event)) {
	if (!process_) {
		if (Running() && !GroupLeft(pid_)) Finish();
		return;
	}
	Drain(kReadPerPoll);
	Show(outPending_, false);
	Show(errorPending_, false);
}

void ProgramRunner::OnForce(wxTimerEvent & WXUNUSED(event)) {
	if (!Running()) return;
	Signal(pid_, wxSIGKILL);
	// With the program still to be collected, Terminated() finishes.
	if (!process_) Finish();
}
