/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#ifndef __Progress__
#define __Progress__

#include <memory>
#include <string>

/**
 * Progress reporting for long operations (file reading, grid calculations).
 *
 * This base class has no UI: it keeps the percentage arithmetic and the
 * current label, never cancels, and is what code outside the application
 * (tests, a command line tool, Python) gets. The application installs a
 * factory (SetFactory) that makes ProgressDialog objects instead, so code
 * that calls Progress::Create() shows a dialog in the GUI.
 *
 * Usage: create one, call ChangeText occasionally and UpdateProgress in an
 * outer loop; stop when UpdateProgress returns false (user canceled).
 */
class Progress {
public:
	typedef std::unique_ptr<Progress> (*Factory)(void);

	Progress(void) : BaseValue(0), ScaleFactor(1.0f) {}
	virtual ~Progress(void) {}

	/// Makes a progress indicator using the installed factory (UI-less by default).
	static std::unique_ptr<Progress> Create(void);
	/// Installs the factory used by Create(); NULL restores the UI-less default.
	static void SetFactory(Factory f);

	/**
	 * Reports progress, BaseValue + ScaleFactor*PercentDone overall.
	 * @param PercentDone A value between 0 and 100 for the current step.
	 * @return false if the user asked to cancel the operation.
	 */
	bool UpdateProgress(float PercentDone) {
		return Report((int) (BaseValue + (long)(PercentDone * ScaleFactor)), Label);
	}
	/// Sets the message shown with the progress, used from the next UpdateProgress.
	void ChangeText(const char * newText) { Label = newText ? newText : ""; }
	/// Offsets the percent by the base value. Use with SetScaleFactor.
	inline void SetBaseValue(long NewVal) { BaseValue = NewVal; }
	/// Scale factor for future UpdateProgress inputs (see UpdateProgress).
	inline void SetScaleFactor(float NewVal) { ScaleFactor = NewVal; }

protected:
	/**
	 * Displays the progress. The default does nothing.
	 * @param PercentDone Overall percentage, 0 to 100.
	 * @param label The current message, UTF-8.
	 * @return false to cancel the operation.
	 */
	virtual bool Report(int /*PercentDone*/, const std::string & /*label*/) { return true; }

private:
	long		BaseValue;		///< The offset for the input percentage.
	float		ScaleFactor;	///< Scale factor for the input percentage.
	std::string	Label;			///< Current message.
};

#endif
