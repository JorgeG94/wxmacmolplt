/*
 * The "Export Publication Image" window.
 */

#include "PublicationImageDialog.h"

#include "Messages.h"
#include "Progress.h"
#include "WxCoreConvert.h"

#include <wx/button.h>
#include <wx/checkbox.h>
#include <wx/choice.h>
#include <wx/dcbuffer.h>
#include <wx/file.h>
#include <wx/filedlg.h>
#include <wx/filename.h>
#include <wx/graphics.h>
#include <wx/log.h>
#include <wx/msgdlg.h>
#include <wx/mstream.h>
#include <wx/settings.h>
#include <wx/sizer.h>
#include <wx/stattext.h>
#include <wx/textctrl.h>
#include <wx/valtext.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>

namespace {

constexpr int kStartWidth = 2400;
constexpr int kStartDpi = 300;
constexpr int kMaxDpi = 10000;
/// The TIFF code for LZW, lossless and widely read.
constexpr int kTiffLzw = 5;
/// The preview's area, in device independent pixels.
constexpr int kPreviewWidth = 480;
constexpr int kPreviewHeight = 360;
/// How long changes are gathered before the preview is drawn again, in ms.
constexpr int kPreviewDelay = 80;

/// The presets, in the order of the style choice.
constexpr PublicationPreset kPresets[] = {PublicationPreset::Soft, PublicationPreset::Flat,
										  PublicationPreset::Glossy};
enum Background { kWhite, kTransparent };

/// A whole number from 1 to maximum, or 0.
int ReadNumber(const wxTextCtrl & field, long maximum) {
	long value = 0;
	if (!field.GetValue().ToLong(&value) || value < 1 || value > maximum) return 0;
	return static_cast<int>(value);
}

/// Shows transparency the usual way, behind the picture's alpha channel.
wxImage OnCheckerboard(const RenderedImage & image, int square) {
	wxImage result = ToWxImage(image, false);
	if (!result.IsOk()) return result;
	unsigned char * rgb = result.GetData();
	for (int y = 0; y < image.height; y++) {
		for (int x = 0; x < image.width; x++) {
			const size_t i = static_cast<size_t>(y) * image.width + x;
			const int alpha = image.rgba[4 * i + 3];
			const int under = ((x / square + y / square) % 2) ? 204 : 255;
			for (int c = 0; c < 3; c++) {
				rgb[3 * i + c] = static_cast<unsigned char>(
					(rgb[3 * i + c] * alpha + under * (255 - alpha) + 127) / 255);
			}
		}
	}
	return result;
}

/// wxWidgets writes a TIFF's alpha channel as an "unspecified" extra sample,
/// which other programs need not take for transparency. Declares it to be what
/// it is, straight alpha, in the first directory of the encoded file.
void DeclareTiffAlpha(unsigned char * data, size_t size) {
	constexpr unsigned kExtraSamplesTag = 338;
	constexpr unsigned kUnassociatedAlpha = 2;
	if (size < 8 || (data[0] != 'I' && data[0] != 'M')) return;
	const bool little = data[0] == 'I';
	const auto read = [data, little](size_t at, int bytes) {
		unsigned long value = 0;
		for (int i = 0; i < bytes; i++)
			value |= static_cast<unsigned long>(data[at + i]) << (8 * (little ? i : bytes - 1 - i));
		return value;
	};
	const size_t directory = read(4, 4);
	if (directory > size - 2) return;
	const size_t entries = read(directory, 2);
	// Each entry: tag (2 bytes), type (2), count (4), value (4).
	for (size_t i = 0; i < entries; i++) {
		const size_t entry = directory + 2 + 12 * i;
		if (entry + 12 > size) return;
		if (read(entry, 2) != kExtraSamplesTag || read(entry + 4, 4) != 1) continue;
		data[entry + 8] = little ? kUnassociatedAlpha : 0;
		data[entry + 9] = little ? 0 : kUnassociatedAlpha;
	}
}

/// Encodes the image and puts it at path, leaving no partial file and keeping
/// an existing one on failure. false if it cannot.
bool WriteImageFile(const wxImage & image, const wxString & path, wxBitmapType type) {
	const wxLogNull quiet; // the caller tells the user
	wxMemoryOutputStream encoded;
	if (!image.SaveFile(encoded, type)) return false;
	unsigned char * data =
		static_cast<unsigned char *>(encoded.GetOutputStreamBuffer()->GetBufferStart());
	if (type == wxBITMAP_TYPE_TIFF && image.HasAlpha()) DeclareTiffAlpha(data, encoded.GetSize());
	wxTempFile file(path); // discards what it wrote unless committed
	if (!file.IsOpened()) return false;
	return file.Write(data, encoded.GetSize()) && file.Commit();
}

} // namespace

/// The picture, letterboxed in a fixed area.
class PublicationImageDialog::Preview : public wxWindow {
public:
	Preview(wxWindow * parent, std::function<void()> onResolutionChange)
		: wxWindow(parent, wxID_ANY), mOnResolutionChange(std::move(onResolutionChange)) {
		SetMinSize(FromDIP(wxSize(kPreviewWidth, kPreviewHeight)));
		SetBackgroundStyle(wxBG_STYLE_PAINT);
		Bind(wxEVT_PAINT, &Preview::OnPaint, this);
	}

	bool AcceptsFocus() const override { return false; }

	/// The size in screen pixels of a picture with these proportions.
	wxSize PixelsFor(double proportions) const {
		const wxSize area = GetMinSize();
		const double width = std::min<double>(area.x, area.y * proportions);
		const double scale = GetContentScaleFactor();
		return wxSize(std::max(1, wxRound(width * scale)),
					  std::max(1, wxRound(width / proportions * scale)));
	}

	/// Shows an image of PixelsFor(proportions) pixels.
	void SetImage(const wxImage & image) {
		mBitmap = image.IsOk() ? wxBitmap(image) : wxBitmap();
		mScale = GetContentScaleFactor();
		Refresh();
	}

private:
	void OnPaint(wxPaintEvent &) {
		wxAutoBufferedPaintDC dc(this);
		dc.SetBackground(wxBrush(wxSystemSettings::GetColour(wxSYS_COLOUR_BTNFACE)));
		dc.Clear();
		if (!mBitmap.IsOk()) return;
		if (mScale != GetContentScaleFactor()) mOnResolutionChange();
		// The bitmap has a pixel per screen pixel: draw it at its logical size.
		const double width = mBitmap.GetWidth() / mScale;
		const double height = mBitmap.GetHeight() / mScale;
		const wxSize area = GetClientSize();
		const double left = std::floor((area.x - width) / 2);
		const double top = std::floor((area.y - height) / 2);
		const std::unique_ptr<wxGraphicsContext> graphics(wxGraphicsContext::Create(dc));
		if (!graphics) return;
		graphics->SetInterpolationQuality(wxINTERPOLATION_BEST);
		graphics->DrawBitmap(mBitmap, left, top, width, height);
		graphics->SetPen(wxPen(wxSystemSettings::GetColour(wxSYS_COLOUR_BTNSHADOW)));
		graphics->SetBrush(*wxTRANSPARENT_BRUSH);
		graphics->DrawRectangle(left, top, width - 1, height - 1);
	}

	const std::function<void()> mOnResolutionChange;
	wxBitmap mBitmap;
	double mScale = 1.0;
};

PublicationImageDialog::PublicationImageDialog(wxWindow * parent, const Scene & scene,
											   CameraMaker makeCamera, const wxSize & viewSize)
	: wxDialog(parent, wxID_ANY, wxT("Export Publication Image")), mScene(scene),
	  mMakeCamera(std::move(makeCamera)),
	  mProportions(static_cast<double>(std::max(1, viewSize.x)) / std::max(1, viewSize.y)),
	  mPreviewTimer(this) {
	CreateControls();
	UpdateSizeInfo();
	RenderPreview();
	CentreOnParent();
}

void PublicationImageDialog::CreateControls() {
	// The order of creation is the Tab order.
	wxFlexGridSizer * grid = new wxFlexGridSizer(2, FromDIP(wxSize(8, 8)));
	const auto addRow = [this, grid](const wxString & label, wxWindow * control) {
		grid->Add(new wxStaticText(this, wxID_ANY, label), 0, wxALIGN_CENTER_VERTICAL);
		grid->Add(control, 0, wxEXPAND);
	};
	const auto numberField = [this, &addRow](const wxString & label, int value) {
		// The label is created first so that screen readers associate the two.
		wxTextCtrl * field =
			new wxTextCtrl(this, wxID_ANY, wxString::Format("%d", value), wxDefaultPosition,
						   wxDefaultSize, 0, wxTextValidator(wxFILTER_DIGITS));
		field->SetMaxLength(6);
		addRow(label, field);
		return field;
	};

	const wxString styles[] = {"Soft", "Flat", "Glossy"};
	mStyle = new wxChoice(this, wxID_ANY, wxDefaultPosition, wxDefaultSize,
						  static_cast<int>(std::size(styles)), styles);
	mStyle->SetSelection(0);
	addRow("Style:", mStyle);

	mWidth = numberField("Width (pixels):", kStartWidth);
	const int height = std::clamp(wxRound(kStartWidth / mProportions), 1, kMaxPublicationImageSide);
	mHeight = numberField("Height (pixels):", height);
	mKeepProportions = new wxCheckBox(this, wxID_ANY, "Keep proportions");
	mKeepProportions->SetValue(true);
	grid->AddSpacer(0);
	grid->Add(mKeepProportions);
	mDpi = numberField("DPI:", kStartDpi);

	const wxString backgrounds[] = {"White", "Transparent"};
	mBackground = new wxChoice(this, wxID_ANY, wxDefaultPosition, wxDefaultSize,
							   static_cast<int>(std::size(backgrounds)), backgrounds);
	mBackground->SetSelection(kWhite);
	addRow("Background:", mBackground);

	wxBoxSizer * controls = new wxBoxSizer(wxVERTICAL);
	controls->Add(grid, 0, wxEXPAND);
	mSizeInfo = new wxStaticText(this, wxID_ANY, wxEmptyString);
	controls->Add(mSizeInfo, 0, wxTOP, FromDIP(12));

	mPreview = new Preview(this, [this] { SchedulePreview(); });
	wxBoxSizer * picture = new wxBoxSizer(wxVERTICAL);
	picture->Add(mPreview);
	const std::vector<std::string> omissions = PublicationImageOmissions(mScene);
	if (!omissions.empty()) {
		wxString list;
		for (const std::string & name : omissions)
			list += (list.empty() ? "" : ", ") + wxString::FromUTF8(name.c_str());
		wxStaticText * note = new wxStaticText(this, wxID_ANY, "Not in the picture: " + list + ".");
		note->Wrap(FromDIP(kPreviewWidth));
		picture->Add(note, 0, wxTOP, FromDIP(8));
	}

	wxBoxSizer * columns = new wxBoxSizer(wxHORIZONTAL);
	columns->Add(controls, 0, wxRIGHT, FromDIP(12));
	columns->Add(picture);

	wxStdDialogButtonSizer * buttons = new wxStdDialogButtonSizer;
	wxButton * save = new wxButton(this, wxID_OK, "Save...");
	save->SetDefault();
	buttons->AddButton(save);
	buttons->AddButton(new wxButton(this, wxID_CANCEL, "Cancel"));
	buttons->Realize();

	wxBoxSizer * top = new wxBoxSizer(wxVERTICAL);
	top->Add(columns, 0, wxALL, FromDIP(12));
	top->Add(buttons, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, FromDIP(12));
	// Room for the longest size line, so the window does not change as it does.
	controls->SetMinSize(FromDIP(wxSize(250, -1)));
	SetSizerAndFit(top);
	mWidth->SetFocus(); // Enter there saves; in a choice it opens the list

	mStyle->Bind(wxEVT_CHOICE, [this](wxCommandEvent &) { SchedulePreview(); });
	mBackground->Bind(wxEVT_CHOICE, [this](wxCommandEvent &) { SchedulePreview(); });
	for (wxTextCtrl * field : {mWidth, mHeight, mDpi}) {
		field->Bind(wxEVT_TEXT, [this, field](wxCommandEvent &) {
			FollowProportions(*field);
			UpdateSizeInfo();
			if (field != mDpi) SchedulePreview();
		});
	}
	mKeepProportions->Bind(wxEVT_CHECKBOX, [this](wxCommandEvent &) {
		const int width = ReadNumber(*mWidth, kMaxPublicationImageSide);
		const int high = ReadNumber(*mHeight, kMaxPublicationImageSide);
		if (mKeepProportions->GetValue() && width && high)
			mProportions = static_cast<double>(width) / high;
	});
	Bind(wxEVT_TIMER, [this](wxTimerEvent &) { RenderPreview(); });
	Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { OnSave(); }, wxID_OK);
}

bool PublicationImageDialog::ReadSize(ImageSize & size, wxString & reason) const {
	size.width = ReadNumber(*mWidth, kMaxPublicationImageSide);
	size.height = ReadNumber(*mHeight, kMaxPublicationImageSide);
	size.dpi = ReadNumber(*mDpi, kMaxDpi);
	if (!size.width || !size.height) {
		reason =
			wxString::Format("Width and height must be 1 to %d pixels.", kMaxPublicationImageSide);
	} else if (static_cast<long long>(size.width) * size.height > kMaxPublicationImagePixels) {
		reason = wxString::Format("Too large to save: %d x %d is more than %lld million pixels.",
								  size.width, size.height, kMaxPublicationImagePixels / 1000000);
	} else if (!size.dpi) {
		reason = wxString::Format("DPI must be 1 to %d.", kMaxDpi);
	} else {
		return true;
	}
	return false;
}

void PublicationImageDialog::FollowProportions(const wxTextCtrl & typed) {
	if (!mKeepProportions->GetValue() || &typed == mDpi) return;
	const int value = ReadNumber(typed, kMaxPublicationImageSide);
	if (!value) return;
	wxTextCtrl * other = &typed == mWidth ? mHeight : mWidth;
	const double follows = &typed == mWidth ? value / mProportions : value * mProportions;
	// Past the limit it shows the number that is too big, and Save says so.
	const int rounded = std::max(1, wxRound(std::min(follows, 999999.0)));
	other->ChangeValue(wxString::Format("%d", rounded)); // sends no event
}

void PublicationImageDialog::UpdateSizeInfo() {
	ImageSize size;
	wxString text;
	const bool usable = ReadSize(size, text);
	if (usable) {
		text = wxString::Format("%.1f x %.1f cm at %d DPI", size.width * 2.54 / size.dpi,
								size.height * 2.54 / size.dpi, size.dpi);
	}
	mSizeInfo->SetLabelText(text);
	mSizeInfo->Wrap(FromDIP(250));
	FindWindow(wxID_OK)->Enable(usable);
	Layout();
}

void PublicationImageDialog::SchedulePreview() {
	// Not restarted while running: one redraw is pending, however many changes.
	if (!mPreviewTimer.IsRunning()) mPreviewTimer.StartOnce(kPreviewDelay);
}

PublicationImageOptions PublicationImageDialog::Options(PublicationQuality quality, int width,
														int height) const {
	PublicationImageOptions options;
	options.style = MakePublicationStyle(kPresets[mStyle->GetSelection()]);
	options.width = width;
	options.height = height;
	options.transparentBackground = mBackground->GetSelection() == kTransparent;
	options.quality = quality;
	return options;
}

void PublicationImageDialog::RenderPreview() {
	const int width = ReadNumber(*mWidth, kMaxPublicationImageSide);
	const int height = ReadNumber(*mHeight, kMaxPublicationImageSide);
	if (!width || !height) return; // half typed: keep what is shown
	const wxSize pixels = mPreview->PixelsFor(static_cast<double>(width) / height);
	const PublicationImageOptions options =
		Options(PublicationQuality::Preview, pixels.x, pixels.y);
	const RenderedImage image =
		RenderPublicationImage(mScene, mMakeCamera(pixels.x, pixels.y), options);
	const int square = std::max(1, wxRound(8 * mPreview->GetContentScaleFactor()));
	mPreview->SetImage(options.transparentBackground ? OnCheckerboard(image, square)
													 : ToWxImage(image));
}

wxString PublicationImageDialog::AskFileName() {
	wxFileDialog chooser(this, "Save Publication Image", wxEmptyString, wxEmptyString,
						 "PNG (*.png)|*.png|TIFF (*.tif;*.tiff)|*.tif;*.tiff",
						 wxFD_SAVE | wxFD_OVERWRITE_PROMPT);
	while (chooser.ShowModal() == wxID_OK) {
		const wxString chosen = chooser.GetPath();
		const wxString extension = wxFileName(chosen).GetExt().Lower();
		if (extension == "png" || extension == "tif" || extension == "tiff") return chosen;
		const wxString path = chosen + (chooser.GetFilterIndex() == 1 ? ".tif" : ".png");
		// The file dialog asked about the name as typed, not about this one.
		if (!wxFileName::FileExists(path) ||
			wxMessageBox(path + " already exists.\nReplace it?", "Save Publication Image",
						 wxYES_NO | wxNO_DEFAULT | wxICON_WARNING, this) == wxYES) {
			return path;
		}
	}
	return wxEmptyString;
}

void PublicationImageDialog::OnSave() {
	ImageSize size;
	wxString reason;
	if (!ReadSize(size, reason)) return;
	const wxString path = AskFileName();
	if (path.empty()) return;
	mPreviewTimer.Stop();
	if (RenderAndWrite(path, size)) EndModal(wxID_OK);
}

bool PublicationImageDialog::RenderAndWrite(const wxString & path, const ImageSize & size) {
	const PublicationImageOptions options =
		Options(PublicationQuality::Final, size.width, size.height);
	bool cancelled = false;
	RenderedImage rendered;
	{
		// Scoped so that its window is gone before anything else is shown.
		const std::unique_ptr<Progress> progress = Progress::Create();
		progress->ChangeText("Rendering the picture...");
		rendered = RenderPublicationImage(mScene, mMakeCamera(size.width, size.height), options,
										  [&](float done) {
											  cancelled = !progress->UpdateProgress(100 * done);
											  return !cancelled;
										  });
	}
	if (cancelled) return false;

	const bool tiff = wxFileName(path).GetExt().Lower() != "png";
	wxImage image = ToWxImage(rendered, options.transparentBackground);
	if (!image.IsOk()) {
		LogWarning("Could not render a %d x %d picture. There may not be enough memory; "
				   "try a smaller size.",
				   size.width, size.height);
		return false;
	}
	image.SetOption(wxIMAGE_OPTION_RESOLUTIONUNIT, wxIMAGE_RESOLUTION_INCHES);
	image.SetOption(wxIMAGE_OPTION_RESOLUTIONX, size.dpi);
	image.SetOption(wxIMAGE_OPTION_RESOLUTIONY, size.dpi);
	if (tiff) image.SetOption(wxIMAGE_OPTION_COMPRESSION, kTiffLzw);
	if (!WriteImageFile(image, path, tiff ? wxBITMAP_TYPE_TIFF : wxBITMAP_TYPE_PNG)) {
		LogWarning("Could not write the picture to %s", ToStd(path).c_str());
		return false;
	}
	return true;
}
