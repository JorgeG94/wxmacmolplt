/*
 * One running program, watched from the GUI thread without blocking it. On Unix
 * the program leads its own process group, so that stopping it also ends what it
 * started.
 */
#ifndef PROGRAMRUNNER_H
#define PROGRAMRUNNER_H

#include "ProgramRunPlan.h"

#include <wx/wx.h>

#include <functional>
#include <string>

class ProgramRunner : public wxEvtHandler {
public:
	/// Takes what the program printed, standard output and errors together.
	using Output = std::function<void(const wxString &)>;
	/// Called once for a started program, after the last of its output. stopped
	/// says that Stop() was called; status is then of no use.
	using Finished = std::function<void(int status, bool stopped)>;

	ProgramRunner(Output output, Finished finished);
	/// Ends a running program as Kill() does.
	~ProgramRunner() override;

	ProgramRunner(const ProgramRunner &) = delete;
	ProgramRunner & operator=(const ProgramRunner &) = delete;

	/// Starts plan's program. False when it cannot be started or one is running;
	/// then nothing is called.
	bool Start(const mmp::RunPlan & plan);
	bool Running() const { return pid_ != 0; }
	bool Stopping() const { return stopping_; }
	/// Asks the program and its children to end, and forces those that have not
	/// done so a few seconds later. Finished follows.
	void Stop();
	/// Ends the program and its children before returning, waiting a moment for
	/// them to do so by themselves. Nothing is called any more.
	void Kill();

private:
	class Process;
	/// Reads at most limit bytes of each stream that are there now.
	void Drain(std::size_t limit);
	void Show(std::string & pending, bool atEnd);
	void Terminated(int status);
	void Finish();
	void Forget();
	void OnPoll(wxTimerEvent & event);
	void OnForce(wxTimerEvent & event);

	Output output_;
	Finished finished_;
	/// Owned while set; deletes itself once it has been detached.
	Process * process_ = nullptr;
	long pid_ = 0; ///< of the program and of its group; 0: none
	bool stopping_ = false;
	int status_ = 0;
	std::string outPending_; ///< read and not yet shown
	std::string errorPending_;
	wxTimer poll_;
	wxTimer force_;
};

#endif
