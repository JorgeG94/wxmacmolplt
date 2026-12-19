/*
 * (c) 2006 Iowa State University
 *     see the LICENSE file in the top level directory
 */

#include "Globals.h"
#include "mmp_gl.h"
#include "ProgressDialog.h"

ProgressDialog::ProgressDialog(void) {
	NextTime = kInitialProgressDisplayDelay;
	progDlg = NULL;
}

ProgressDialog::~ProgressDialog(void) {
	if (progDlg) {
		progDlg->Destroy();
	}
}

bool ProgressDialog::Report(int PercentDone, const std::string & label) {
	bool result = true;
	long ctime = timer.Time();
	if (progDlg) {
		//This check is probably not really needed, but it keeps us from calling
		//the update function (which calls Yield) too frequently.
		if (ctime > NextTime) {
			result = progDlg->Update(PercentDone, wxString::FromUTF8(label.c_str()));
			NextTime = ctime + kProgessDialogSleepTime;
		}
	} else if (kInitialProgressDisplayDelay < ctime) {
		progDlg = new wxProgressDialog(wxT("progress"), wxString::FromUTF8(label.c_str()), 100, NULL,
									   wxPD_APP_MODAL | wxPD_CAN_ABORT |
									   wxPD_AUTO_HIDE);
		result = progDlg->Update(PercentDone, wxString::FromUTF8(label.c_str()));
		NextTime = ctime + kProgessDialogSleepTime;
	}
	return result;
}
