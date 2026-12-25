/*
 * The "Export Publication Image" window: choose the style, size and
 * background of a ray traced picture of the current view, see a preview and
 * save it as PNG or TIFF.
 */

#ifndef MMP_PUBLICATION_IMAGE_DIALOG_H
#define MMP_PUBLICATION_IMAGE_DIALOG_H

#include "Camera.h"
#include "PublicationImage.h"

#include <wx/dialog.h>
#include <wx/string.h>
#include <wx/timer.h>

#include <functional>

class wxCheckBox;
class wxChoice;
class wxStaticText;
class wxTextCtrl;

class PublicationImageDialog : public wxDialog {
public:
	/// The camera that shows all of the view in an image of this size.
	using CameraMaker = std::function<Camera(int width, int height)>;

	/**
	 * @param parent The window the dialog belongs to.
	 * @param scene What to draw. Referenced, not copied: keep it alive.
	 * @param makeCamera Called for the preview and for the saved picture.
	 * @param viewSize The size of the view, for the proportions to start with.
	 */
	PublicationImageDialog(wxWindow * parent, const Scene & scene, CameraMaker makeCamera,
						   const wxSize & viewSize);

private:
	class Preview;

	/// What the size fields say, once they are all usable.
	struct ImageSize {
		int width = 0;
		int height = 0;
		int dpi = 0;
	};

	void CreateControls();
	/// Reads the size fields; false, with the reason, when nothing can be saved.
	bool ReadSize(ImageSize & size, wxString & reason) const;
	/// Makes the other dimension follow the one typed, with "Keep proportions".
	void FollowProportions(const wxTextCtrl & typed);
	void UpdateSizeInfo();
	void SchedulePreview();
	void RenderPreview();
	PublicationImageOptions Options(PublicationQuality quality, int width, int height) const;

	void OnSave();
	/// Asks where to save; empty if the user gave up.
	wxString AskFileName();
	/// Renders at full quality and writes the file; false if cancelled or failed.
	bool RenderAndWrite(const wxString & path, const ImageSize & size);

	const Scene & mScene;
	const CameraMaker mMakeCamera;
	double mProportions; ///< width/height held by "Keep proportions"

	// Child windows: wxWidgets owns and deletes them.
	wxChoice * mStyle = nullptr;
	wxTextCtrl * mWidth = nullptr;
	wxTextCtrl * mHeight = nullptr;
	wxCheckBox * mKeepProportions = nullptr;
	wxTextCtrl * mDpi = nullptr;
	wxChoice * mBackground = nullptr;
	wxStaticText * mSizeInfo = nullptr;
	Preview * mPreview = nullptr;

	wxTimer mPreviewTimer; ///< Runs while a redraw of the preview is pending.
};

#endif
