/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#ifndef __ProgressDialog__
#define __ProgressDialog__

#include "Progress.h"
#include <wx/stopwatch.h>
#include <wx/progdlg.h>

/// The default initial delay (in ms) between object create and the display of the dialog
#define kInitialProgressDisplayDelay	200
/// The default minimum time (in ms) between actual dialog update calls
#define kProgessDialogSleepTime	10

/**
 * Progress shown in a wxProgressDialog. The dialog is not created until the
 * operation has run for kInitialProgressDisplayDelay ms, so quick operations
 * don't flash a dialog, and is then updated at most every
 * kProgessDialogSleepTime ms. Cancel in the dialog cancels the operation.
 */
class ProgressDialog : public Progress {
public:
	ProgressDialog(void);
	~ProgressDialog(void);

protected:
	bool Report(int PercentDone, const std::string & label) override;

private:
	long				NextTime;	///< The next time the dialog will be updated.
	wxStopWatch			timer;		///< Tracks the delays.
	wxProgressDialog *	progDlg;	///< The dialog, once shown.
};

#endif
