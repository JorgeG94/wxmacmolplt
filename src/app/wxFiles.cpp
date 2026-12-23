/*
 *  (c) 2006 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Routines to manage the open/save file interfaces

	Created by Brett Bode 3/2006
*/

#include "Globals.h"
#include "mmp_gl.h"
#include "GlobalExceptions.h"
#include "Progress.h"
#include "MoleculeData.h"
#include "MolDisplayWin.h"
#include "BFiles.h"
#include "myFiles.h"
#include "InputData.h"
#include "inputfileeditor.h"
#include "Prefs.h"
#include "exportoptionsdialog.h"
#include "energyplotdialog.h"
#include <wx/wfstream.h>
#include <wx/anidecod.h>
#include <wx/filename.h>

	//Prompt for a filename and then write out a valid input file for GAMESS
long MolDisplayWin::WriteInputFile() {
	InputData * input = MainData->GetInputData();
	if (!input) return -1;

	wxString filePath = wxFileSelector(wxT("Save As"), wxT(""), wxT(""), wxT(""),
							  wxT("GAMESS input files (*.inp)|*.inp"),
							  wxFD_SAVE | wxFD_OVERWRITE_PROMPT,
							  this);

	if(!filePath.IsEmpty()) {
		return input->WriteInputFile(std::string(filePath.mb_str(wxConvUTF8)), MainData, GetPrefs());
	}
	return -1;
}

//Output the GAMESS input file to a temp file, then open a text editor for the user.
long MolDisplayWin::WriteEditInputFile() {
	InputData * input = MainData->GetInputData();
	if (!input) return -1;

	wxFile * t=NULL;
	wxString tempfile = wxFileName::CreateTempFileName(wxString(_("MacMolPlt_temp_")), t);

	if(!tempfile.IsEmpty()) {
		long result = input->WriteInputFile(std::string(tempfile.mb_str(wxConvUTF8)), MainData, GetPrefs());
		if (result <= 0) { // WriteInputFile has told the user
			wxRemoveFile(tempfile);
			return result;
		}
		InputFileEditor * leditor = new InputFileEditor(this);
		if (leditor) {
			leditor->LoadFile(tempfile);
			leditor->Layout();
			leditor->Show();
		}
		return result;
	}
	return -1;
}



#include <wx/quantize.h>

void MolDisplayWin::WriteGIFMovie(wxString & filepath, ExportOptionsDialog * dlg) {
	wxImageArray images;
	int AnimateTime = 10*Prefs->GetAnimateTime();
	bool killEPlotWin=false, includeEP = false;
	int savedEPlotWidth, savedEPlotHeight;
	wxBitmap  *bmp=NULL, *ePlotbmp=NULL;
	wxMemoryDC memDC, ePlotmemDC;
	long saveFrame = MainData->GetCurrentFrame();

	try {
		ProgressInd = Progress::Create();
		if (!ProgressInd) throw MemoryError();
		ProgressInd->ChangeText("Creating Animated GIF... Patience...");
			//Setup a memory draw context to buffer each image at the full resolution
		bmp = new wxBitmap(dlg->getWidth(),
						   dlg->getHeight());
		memDC.SelectObject(*bmp);
			//Set the line width appropriate to the resolution (reset at the end)
		Prefs->SetLineWidth(dlg->getImageRatio());

		if (dlg->GetMovieChoice() == 0) {	//Multi-frame animation
			ProgressInd->SetScaleFactor(100.0f / MainData->GetNumFrames());
			includeEP = dlg->AddEnergyPlot();
			
			if(includeEP) {	//Add the energy plot to the movie
				if(!energyPlotWindow) {	//If the energy plot window is not open, temporarily open it
					energyPlotWindow = new EnergyPlotDialog(this);
					killEPlotWin = true;
				}
				else {
					energyPlotWindow->GetSize(&savedEPlotWidth, &savedEPlotHeight);
				}
				energyPlotWindow->SetSize(dlg->getHeight(), dlg->getHeight());
				energyPlotWindow->Show(true);
				energyPlotWindow->Update();
				//Setup a draw context for the extended image size including the energy plot
				ePlotbmp = new wxBitmap(dlg->getWidth()+dlg->getHeight(),
										dlg->getHeight());
				ePlotmemDC.SelectObject(*ePlotbmp);
			}

			for(int i = 1; i <= MainData->GetNumFrames(); ++i) {
				if(!ProgressInd->UpdateProgress((float)i)) {
					throw UserCancel();
				}
				
				MainData->SetCurrentFrame(i);
				
				for (long iSurf = 0; iSurf < MainData->GetCurrentFramePtr()->GetNumSurfaces(); iSurf++)
					MainData->GetCurrentFramePtr()->GetSurface(iSurf)->RotateEvent(MainData);
				MainData->ResetRotation();
				ReleaseLists();
					//Generate the possibly hi-res image
				if (!glCanvas->GenerateHiResImageForExport(&memDC)) {
					throw UserCancel();	// the user has been told
				}
				wxImage frame;
				
				if(dlg->AddEnergyPlot()) {
						//update the energy plot, copy it, then copy both bitmaps to the extended buffer
					energyPlotWindow->FrameChanged();
					wxBitmap *epBitmap = NULL;
					energyPlotWindow->CopyToBitMap(&epBitmap);
					if(epBitmap == NULL) {
						wxLogMessage(_("Error! Unable to copy energy plot. Aborted!"));
						throw UserCancel();
					}
					ePlotmemDC.Clear();
					ePlotmemDC.DrawBitmap(*bmp, 0, 0);
					ePlotmemDC.DrawBitmap(*epBitmap, dlg->getWidth(), 0);
					//finally create the image off of the extended bitmap.
					frame = ePlotbmp->ConvertToImage();
					delete epBitmap;
				} else	// or standard bitmap
					frame = bmp->ConvertToImage();
					//GIFs require this step to reduce the colors
				wxQuantize::Quantize(frame, frame);
				if (frame.HasAlpha()) {
					frame.ConvertAlphaToMask();
				}
				images.push_back(frame);
			}
		} else { //normal mode movie
			bool savedrawmode=false;
			if(!MainData->GetCurrentFramePtr()->GetFrequencies()) {
				wxLogMessage(_("Error! No normal modes found when trying to create a normal mode animation. Aborted!"));
				throw UserCancel();
			}
			Frame * lFrame = MainData->GetCurrentFramePtr();

			const VibRec * vibs = lFrame->GetFrequencies();
			const CPoint3D * modeVectors =
				vibs->GetModeVectors(vibs->GetCurrentMode(), lFrame->GetNumAtoms());
			if (!modeVectors) {
				wxLogMessage(_("Error! No normal modes found when trying to create a normal mode "
							   "animation. Aborted!"));
				throw UserCancel();
			}
			long AnimationSpeed = Prefs->GetAnimationSpeed();
			float offsetFactor = 1.0f/(4.5f*AnimationSpeed);
			float VectorScale = Prefs->GetVectorScale();
			CPoint3D *ModeOffset = new CPoint3D[lFrame->GetNumAtoms()];
			if(!ModeOffset) {
				wxLogMessage(_("Unable to allocate memory for ModeOffset. Aborted!"));
				throw UserCancel();
			}
			CPoint3D *SavedAtoms = new CPoint3D[lFrame->GetNumAtoms()];
			if(!SavedAtoms) {
				wxLogMessage(_("Unable to allocate memory for SavedAtoms. Aborted!"));
				delete[] ModeOffset;
				throw UserCancel();
			}
			if (MainData->GetDrawMode()) {
				savedrawmode=true;
				if(!Prefs->GetAnimateMode()) MainData->SetDrawMode(false);
			}

			mpAtom *lAtoms = lFrame->GetAtomData();
			long iatm;
			for(iatm = 0; iatm < (lFrame->GetNumAtoms()); ++iatm) {
				SavedAtoms[iatm] = lAtoms[iatm].Position;
				ModeOffset[iatm] = modeVectors[iatm];
				ModeOffset[iatm] *= VectorScale;
			}
			MainData->ResetRotation();
			ReleaseLists();
			
			if(AnimateTime < 1) AnimateTime = 1;
			
			long npoint = 0;
			long inc = 1;
			
			ProgressInd->SetScaleFactor(100.0f / (float)(4 * AnimationSpeed));
			
			for(long i = 0; i < (4 * AnimationSpeed); i++) {
				if(!ProgressInd->UpdateProgress((float)i)) {
					for (iatm=0; iatm<(lFrame->GetNumAtoms()); iatm++) {
						lAtoms[iatm].Position = SavedAtoms[iatm];
					}
					MainData->ResetRotation();
					
					MainData->SetDrawMode(savedrawmode);
					ReleaseLists();
					
					delete [] ModeOffset;
					delete [] SavedAtoms;

					throw UserCancel();
				}
				if((npoint == AnimationSpeed) || (npoint == -AnimationSpeed)) {
					inc *= -1;
					offsetFactor *= -1.0;
				}
				npoint += inc;
				
				if (!glCanvas->GenerateHiResImageForExport(&memDC)) {
					// The user has been told: put the model back as for a cancel.
					for (iatm=0; iatm<(lFrame->GetNumAtoms()); iatm++) {
						lAtoms[iatm].Position = SavedAtoms[iatm];
					}
					MainData->ResetRotation();
					MainData->SetDrawMode(savedrawmode);
					ReleaseLists();
					delete [] ModeOffset;
					delete [] SavedAtoms;
					throw UserCancel();
				}
				wxImage frame = bmp->ConvertToImage();
				wxQuantize::Quantize(frame, frame);
				if (frame.HasAlpha()) {
					frame.ConvertAlphaToMask();
				}

				images.push_back(frame);
				
				for (iatm=0; iatm<(lFrame->GetNumAtoms()); iatm++) {
					lAtoms[iatm].Position.x += offsetFactor * (ModeOffset[iatm].x);
					lAtoms[iatm].Position.y += offsetFactor * (ModeOffset[iatm].y);
					lAtoms[iatm].Position.z += offsetFactor * (ModeOffset[iatm].z);
				}
				
				MainData->ResetRotation();
				ReleaseLists();
			}

			for (iatm=0; iatm<(lFrame->GetNumAtoms()); iatm++) {
				lAtoms[iatm].Position = SavedAtoms[iatm];
			}
			MainData->ResetRotation();
			
			MainData->SetDrawMode(savedrawmode);
			ReleaseLists();
			
			delete [] ModeOffset;
			delete [] SavedAtoms;
		}
		
		//Series of frames is complete, now save to the requested file.
		if(!filepath.Lower().Matches(wxT("*.gif"))) {
			
			filepath.Append(wxT(".gif"));
		}
		wxFileOutputStream outFile(filepath);
		if (outFile.IsOk()) {
			wxGIFHandler * gfhandler = (wxGIFHandler *) wxImage::FindHandler(wxBITMAP_TYPE_GIF);
			gfhandler->SaveAnimation(images, &outFile, true, AnimateTime);
		} else {
			wxLogMessage(_("Unable to open the requested file. Aborted!"));
		}
	}
	catch (UserCancel & p) {
		//User canceled, just cleanup and exit
	}

	//Cleanup any memory and reset the windows to their entry state
	ProgressInd.reset();
	Prefs->SetLineWidth(1);
	memDC.SelectObject(wxNullBitmap); // bmp has now been destroyed
	ePlotmemDC.SelectObject(wxNullBitmap);
	if(includeEP) {
		if(killEPlotWin) {
			delete energyPlotWindow;
			energyPlotWindow = NULL;
		}
		else {
			energyPlotWindow->SetSize(savedEPlotWidth, savedEPlotHeight);
			energyPlotWindow->FrameChanged();
		}
	}
	ChangeFrames(saveFrame);
	
}
