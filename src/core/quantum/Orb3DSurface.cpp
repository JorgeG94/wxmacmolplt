/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	Orb3DSurface.cpp

	MO grid for the 3D orbital surface and its worker threads. Split out of
	orbitals.cpp.
*/

#include "Globals.h"
#include "Progress.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BasisSet.h"
#include "GlobalExceptions.h"
#include "SurfaceTypes.h"
#include "WorkerThread.h"
#include "Math3D.h"
#include <stdio.h>
#include <string.h>
#include <iostream>
#include "OrbitalsInternal.h"
#include <algorithm>


//#define UseSimpleCode
typedef struct Orb3DGridData {
	Orb3DSurface *	Surf;
	long	xStart;
	long	xEnd;
	const mpAtom *	Atoms;
	const BasisSet *	Basis;
	const float	*	MOVector;
	long		NumAtoms;
	float		GridMax;
	long		PercentDone;
	const std::vector<int> * atomScreen;
	const std::vector<int> * shellScreen;
	const std::vector<int> * shellIndex;
	const std::vector<int> * shellTypes;
	const std::vector<short> * shellsPerAtom;
	const std::vector<float> * reducedVector;
	const std::vector<CPoint3D> * atomList;
} Orb3DGridData;

//derive a class from WorkerThread that we will use to create the child threads
class Orb3DThread : public WorkerThread {
public:
	Orb3DThread(Orb3DGridData * data);
	virtual void * Entry();
	
	long GetPercentDone(void) const {return myData->PercentDone;};
	float GetGridMax(void) const {return myData->GridMax;};
	
	Orb3DGridData * myData;
};
Orb3DThread::Orb3DThread(Orb3DGridData * data) {
	myData = data;
}
void * Orb3DThread::Entry() {
#ifdef UseSimpleCode
	myData->GridMax = myData->Surf->CalculateGrid(myData->xStart, myData->xEnd, myData->Atoms, myData->Basis,
												  myData->MOVector, myData->NumAtoms, NULL, &(myData->PercentDone),
												  myData->atomScreen, myData->shellScreen,
												  true);
#else
	myData->GridMax = myData->Surf->CalculateGridStreamlined(myData->xStart, myData->xEnd,
															 *(myData->atomList), myData->Basis,
															 *(myData->reducedVector), myData->NumAtoms,
															 NULL, &(myData->PercentDone),
															 myData->atomScreen, myData->shellScreen,
															 *(myData->shellTypes), *(myData->shellIndex),
															 *(myData->shellsPerAtom), true);
#endif
	myData->PercentDone = 100;
	return NULL;
}
typedef Orb3DThread * Orb3DThreadPtr;


//Generates a 3D grid over the specified MO in the plane specified.
//NOTE: This routine assumes that the atomic coordinates are in Angstroms and are thus
//converted to Bohr when used.
void Orb3DSurface::CalculateMOGrid(MoleculeData *lData, Progress * lProgress) {
	Frame *	lFrame = lData->GetCurrentFramePtr();

	if (PlotOrb < 0) {
		FreeGrid();
		return;
	}
	OrbitalRec	*MOs=NULL;
	//Get the appropriate MO vector
	BasisSet * Basis = lData->GetBasisSet();
	long NumBasisFuncs = Basis->GetNumBasisFuncs(UseSphericalHarmonics());
	float		*MOVector=NULL;
	if (UseAOs()) {	//Use AOs
		MOs = (OrbitalRec *) 1;
		MOVector = new float[NumBasisFuncs];
		if (MOVector) {
			for (long i=0; i<NumBasisFuncs; i++) MOVector[i] = 0.0;
			MOVector[PlotOrb] = 1.0;	//Set the desired AO to 1
		}
	} else {
		if ((TargetSet >= 0) && (TargetSet < lFrame->Orbs.size())) {
			MOs = lFrame->Orbs[TargetSet];
			if (MOs != NULL) {	//They should never be NULL!
				if (UseBetaSet()) {
					if (PlotOrb>=MOs->NumBetaOrbs) {
						FreeGrid();
						return;
					}	//select the start of the desired vector
					MOVector = &(MOs->VectorsB[NumBasisFuncs*PlotOrb]);
				} else {
					if (PlotOrb>=MOs->NumAlphaOrbs) {
						FreeGrid();
						return;
					}
					MOVector = &(MOs->Vectors[NumBasisFuncs*PlotOrb]);
				}
			}
		}
	}
	
	if (MOs==NULL) {	//Invalid orbitals set choice, free memory and return
		FreeGrid();
		return;
	}
	if (MOVector == NULL) throw MemoryError();
	SetupGridParameters(lFrame);	//Define the 3D volume

		//allocate the memory needed for the grid
	long		NumPoints = NumXGridPoints*NumYGridPoints*NumZGridPoints;

	if (!Grid.empty() && ((long) Grid.size() != NumPoints)) {
		FreeGrid();
	}
	if (Grid.empty()) {
			//Attempt to allocate memory for the 3D grid
		AllocateGrid(NumPoints);
	}
		//If the memory allocation failed the MO calculation can not be done
	if (Grid.empty()) return;
		//If sufficient memory is available then setup pointers for fast local use
	float * lGrid;
	lGrid = Grid.data();
	GridMax = -1.0e20;	//init the Grid max to a value sure to be changed later
	
	std::vector<int> AtomScreen;
	std::vector<int> ShellScreen;
	std::vector<CPoint3D> atomList;
	std::vector<short> shellsPerAtom;
	std::vector<float> reducedVector;
	std::vector<int> shellTypes;
	std::vector<int> shellIndex;
	
	SetupMOScreens(Basis, MOVector, lFrame->Atoms.data(), AtomScreen, ShellScreen, lFrame->GetNumAtoms(), atomList, shellsPerAtom, reducedVector, shellTypes, shellIndex, UseSphericalHarmonics());
	
//#if 0
		if (WorkerThread::GetCPUCount() > 1) {
			int myCPUCount = WorkerThread::ThreadsFor(NumXGridPoints);
			//Ok we have multiple CPUs so create a worker thread for each CPU and split up the grid calculation
			//not sure if this is needed. It appears the default is 1?
			//		wxThread::SetConcurrency(myCPUCount);
			
			Orb3DGridData * DataPtrs = new Orb3DGridData[myCPUCount];
			int i;
			Orb3DThreadPtr * myThreads = new Orb3DThreadPtr[myCPUCount];
			long start=0;
			for (i=0; i<myCPUCount; i++) {
				DataPtrs[i].Surf = this;
				DataPtrs[i].xStart = start;
				start = WorkerThread::SliceEnd(NumXGridPoints, i, myCPUCount);
				DataPtrs[i].xEnd = start;
				DataPtrs[i].Atoms = lFrame->Atoms.data();
				DataPtrs[i].Basis = Basis;
				DataPtrs[i].MOVector = MOVector;
				DataPtrs[i].NumAtoms = lFrame->GetNumAtoms();
				DataPtrs[i].PercentDone = 0;
				DataPtrs[i].atomScreen = &AtomScreen;
				DataPtrs[i].shellScreen = &ShellScreen;
				DataPtrs[i].atomList = &atomList;
				DataPtrs[i].shellsPerAtom = &shellsPerAtom;
				DataPtrs[i].reducedVector = &reducedVector;
				DataPtrs[i].shellTypes = &shellTypes;
				DataPtrs[i].shellIndex = &shellIndex;
				
				//Create the actual thread
				myThreads[i] = new Orb3DThread(&(DataPtrs[i]));
				//and fire it off, note my class is always a joinable thread so we will wait on it eventually
				myThreads[i]->Run();
			}
			
			long NumTasksRunning=myCPUCount;
			long	TotalPercent;
			while (NumTasksRunning > 0) {
				TotalPercent = 0;
				for (i=0; i<myCPUCount; i++) {
					TotalPercent += DataPtrs[i].PercentDone;
					if (myThreads[i] != NULL) {
						if (! myThreads[i]->IsAlive()) {
							//The thread is terminating
							myThreads[i]->Wait();
							GridMax = std::max(GridMax, DataPtrs[i].GridMax);
							delete myThreads[i];
							myThreads[i] = NULL;
							NumTasksRunning --;
						}
					}
				}
				TotalPercent /= myCPUCount;
				//Give up the CPU and check for cancels
				if (!lProgress->UpdateProgress(TotalPercent)) {	//User canceled so clean things up and abort
					for (i=0; i<myCPUCount; i++) {
						if (myThreads[i] != NULL) {
							//The docs seem to indicate that Wait causes a thread to terminate,
							//however this does not seem to be true. Wait appears to have the 
							//expected semantics that it blocks until the thread exits. Delete
							//appears to be what is needed.
							myThreads[i]->Delete();
							delete myThreads[i];
							myThreads[i] = NULL;
							NumTasksRunning --;
						}
					}
					GridMax = 1.0;
					FreeGrid();
				} else {
					MilliSleep(100);
				}
			}
			
			delete [] DataPtrs;
			delete[] myThreads;
		} else
		{
//			StopWatch timer;
//			long CheckTime = timer.Time();
//			long selfTime = CheckTime;
			long junk;	//just a placeholder, not used for cooperative tasks
#ifdef UseSimpleCode
			GridMax = CalculateGrid(0,NumXGridPoints,lFrame->Atoms.data(), Basis, MOVector,
									lFrame->GetNumAtoms(), lProgress, &junk, &AtomScreen, &ShellScreen, false);
//			wxString foo2;
//			CheckTime =timer.Time();
//			foo2 << wxT(" CalculateGrid selftime is ") << CheckTime -selfTime << wxT(" GridMax = ") << GridMax;
#else
			//			wxLogMessage(foo2);
			GridMax = CalculateGridStreamlined(0,NumXGridPoints, atomList, Basis, reducedVector,
					lFrame->GetNumAtoms(), lProgress, &junk, &AtomScreen, &ShellScreen, shellTypes, shellIndex, shellsPerAtom, false);
//			wxString foo;
//			foo << wxT(" CalculateGridStreamLined selftime is ") << timer.Time() -CheckTime << wxT(" GridMax = ") << GridMax;
//			wxLogMessage(foo);
#endif
	}
		//Unlock the grid handle and return
	if (Options & 1) delete [] MOVector;
		//Convert the grid values to Angstroms
	Origin *= kBohr2AngConversion;
	XGridInc *= kBohr2AngConversion;
	YGridInc *= kBohr2AngConversion;
	ZGridInc *= kBohr2AngConversion;
}
float Orb3DSurface::CalculateGrid(long xStart, long xEnd, const mpAtom * const Atoms, const BasisSet * const Basis,
		const float * const MOVector, long NumAtoms, Progress * lProgress, long * PercentDone, 
								  const std::vector<int> * const /*atomScreen*/, const std::vector<int> * const /*shellScreen*/, bool MPTask) {
	float lGridMax = -1.0e20;
	float lGridMin = 1.0e20;
	float XGridValue, YGridValue, ZGridValue;
	long	iXPt, iYPt, iZPt;
	long n=xStart*(NumYGridPoints*NumZGridPoints);
	float * lGrid;
	StopWatch timer;
	long CheckTime = timer.Time();
//	long selfTime = CheckTime;
	lGrid = Grid.data();
	float PhaseChange = 1.0;
	if (GetPhaseChange()) PhaseChange = -1.0;

	XGridValue = Origin.x + xStart * XGridInc;
	for (iXPt=xStart; iXPt<xEnd; iXPt++) {
			//Note the percent done for MP tasks such that the progress dlog can be updated
		if (MPTask) *PercentDone = 100*(iXPt-xStart)/(xEnd-xStart);
		YGridValue = Origin.y;
		for (iYPt=0; iYPt<NumYGridPoints; iYPt++) {
			if (!MPTask) {
					//Give up the CPU and check for cancels if running cooperatively
				if (!lProgress->UpdateProgress(100*iXPt/xEnd)) {	//User canceled so clean things up and abort
					FreeGrid();
					return 0.0;
				}
			}
			else {
				long tempTime  = timer.Time();
				if ((tempTime - CheckTime) > 50) {
					CheckTime = tempTime;
					if ((WorkerThread::This())->TestDestroy()) {
						//Getting here means the caller has requested a cancel so exit
						return 0.0;
					}
				}
			}
			ZGridValue = Origin.z;
			for (iZPt=0; iZPt<NumZGridPoints; iZPt++) {
				lGrid[n] = PhaseChange * CalculateMOAmplitude(XGridValue, YGridValue, ZGridValue,
					Atoms, Basis, MOVector, NumAtoms,UseSphericalHarmonics());
//				lGrid[n] = PhaseChange * CalculateMOAmplitude2(XGridValue, YGridValue, ZGridValue,
//															  Atoms, Basis, MOVector, NumAtoms,
//															  atomScreen, shellScreen, UseSphericalHarmonics());
			
				lGridMax = std::max(lGridMax, lGrid[n]);
				lGridMin = std::min(lGridMin, lGrid[n]);
				n++;
				ZGridValue += ZGridInc;
			}
			YGridValue += YGridInc;
		}
		XGridValue += XGridInc;
	}
	lGridMax = std::max(lGridMax, fabs(lGridMin));
//	wxString foo;
//	foo << wxT(" CalculateGrid sefltime for ") << (xEnd-xStart)*NumYGridPoints*NumZGridPoints <<
//	wxT(" points is ") << timer.Time() -selfTime;
//	wxLogMessage(foo);
	return lGridMax;
}
float Orb3DSurface::CalculateGridStreamlined(long xStart, long xEnd, const std::vector<CPoint3D> & atomList, const BasisSet * const Basis,
								  const std::vector<float> & reducedVector, long /*NumAtoms*/, Progress * lProgress, long * PercentDone,
											 const std::vector<int> * const /*atomScreen*/, const std::vector<int> * const /*shellScreen*/, const std::vector<int> & shellTypes, const std::vector<int> & shellIndex, const std::vector<short> & shellsPerAtom, bool MPTask) {
	StopWatch timer;
	long CheckTime = timer.Time();
//	long selfTime = CheckTime;
	//Set up normalization constants for d,f,g functions
//	float sqrt3 = sqrt(3.0);
//	float onedsqrt3 = 1/sqrt3;
//	float sqrt5 = sqrt(5.0);
//	float sqrt7 = sqrt(7.0);
//	float sqrt9 = 3.0;
//	float sqrt11 = sqrt(11.0);
//	float sqrt13 = sqrt(13.0);
	//this is a test fucntion for optimization ideas. If useful need to break down some of them in to separate levels.
	//Start by creating a sorted, reduced atom, shell and vector
//	std::vector<CPoint3D> atomList;
//	std::vector<short> shellsPerAtom;
//	atomList.reserve(NumAtoms);
//	shellsPerAtom.reserve(NumAtoms);
//	std::vector<float> reducedVector2;
//	reducedVector2.reserve(Basis->GetNumBasisFuncs(false));
//	std::vector<int> shellTypes2;
//	std::vector<int> shellIndex2;
	const std::vector<BasisShell> & Shells=Basis->Shells;
	int nShell = 0, ivec=0;
	//this may seem redundant but doing it once here pulls some logic out of the loop over grid points so saves a lot later.
/*	for (int iatom=0; iatom<NumAtoms; iatom++) {
		int shellpatom=0;
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
			//Now multiply by the appropriate x, y, z factors
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics()) type += 10;
			if (((*shellScreen)[nShell])==0) {
				shellTypes2.push_back(type);
				shellIndex2.push_back(ishell);
				shellpatom++;
			}
			switch (type) {
				case LShell:
				case SHLShell:
					//The p part of the L shell must be handled seperately since it has two
					//normalization factors for the same shell
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(MOVector[ivec+3]);
					}
					ivec += 4;
					break;
				case SShell:
				case SHSShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
					}
					ivec += 1;
					break;
				case PShell:
				case SHPShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
					}
					ivec += 3;
					break;
				case DShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt3*MOVector[ivec+3]);
						reducedVector.push_back(sqrt3*MOVector[ivec+4]);
						reducedVector.push_back(sqrt3*MOVector[ivec+5]);
					}
					ivec += 6;
					break;
				case FShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt5*MOVector[ivec+3]);
						reducedVector.push_back(sqrt5*MOVector[ivec+4]);
						reducedVector.push_back(sqrt5*MOVector[ivec+5]);
						reducedVector.push_back(sqrt5*MOVector[ivec+6]);
						reducedVector.push_back(sqrt5*MOVector[ivec+7]);
						reducedVector.push_back(sqrt5*MOVector[ivec+8]);
						reducedVector.push_back(sqrt5*sqrt3*MOVector[ivec+9]);
					}
					ivec += 10;
					break;
				case GShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt7*MOVector[ivec+3]);
						reducedVector.push_back(sqrt7*MOVector[ivec+4]);
						reducedVector.push_back(sqrt7*MOVector[ivec+5]);
						reducedVector.push_back(sqrt7*MOVector[ivec+6]);
						reducedVector.push_back(sqrt7*MOVector[ivec+7]);
						reducedVector.push_back(sqrt7*MOVector[ivec+8]);
						reducedVector.push_back(sqrt7*sqrt5*onedsqrt3*MOVector[ivec+9]);
						reducedVector.push_back(sqrt7*sqrt5*onedsqrt3*MOVector[ivec+10]);
						reducedVector.push_back(sqrt7*sqrt5*onedsqrt3*MOVector[ivec+11]);
						reducedVector.push_back(sqrt7*sqrt5*MOVector[ivec+12]);
						reducedVector.push_back(sqrt7*sqrt5*MOVector[ivec+13]);
						reducedVector.push_back(sqrt7*sqrt5*MOVector[ivec+14]);
					}
					ivec += 15;
					break;
				case HShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt9*MOVector[ivec+3]);
						reducedVector.push_back(sqrt9*MOVector[ivec+4]);
						reducedVector.push_back(sqrt9*MOVector[ivec+5]);
						reducedVector.push_back(sqrt9*MOVector[ivec+6]);
						reducedVector.push_back(sqrt9*MOVector[ivec+7]);
						reducedVector.push_back(sqrt9*MOVector[ivec+8]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+9]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+10]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+11]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+12]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+13]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+14]);
						reducedVector.push_back(sqrt9*sqrt7*MOVector[ivec+15]);
						reducedVector.push_back(sqrt9*sqrt7*MOVector[ivec+16]);
						reducedVector.push_back(sqrt9*sqrt7*MOVector[ivec+17]);
						reducedVector.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*MOVector[ivec+18]);
						reducedVector.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*MOVector[ivec+19]);
						reducedVector.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*MOVector[ivec+20]);
					}
					ivec += 21;
					break;
				case IShell:
					if (((*shellScreen)[nShell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt11*MOVector[ivec+3]);
						reducedVector.push_back(sqrt11*MOVector[ivec+4]);
						reducedVector.push_back(sqrt11*MOVector[ivec+5]);
						reducedVector.push_back(sqrt11*MOVector[ivec+6]);
						reducedVector.push_back(sqrt11*MOVector[ivec+7]);
						reducedVector.push_back(sqrt11*MOVector[ivec+8]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+9]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+10]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+11]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+12]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+13]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+14]);
						reducedVector.push_back(sqrt11*sqrt9*MOVector[ivec+15]);
						reducedVector.push_back(sqrt11*sqrt9*MOVector[ivec+16]);
						reducedVector.push_back(sqrt11*sqrt9*MOVector[ivec+17]);
						reducedVector.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*MOVector[ivec+18]);
						reducedVector.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*MOVector[ivec+19]);
						reducedVector.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*MOVector[ivec+20]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+21]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+22]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+23]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+24]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+25]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+26]);
						reducedVector.push_back(sqrt11*sqrt5*sqrt7*MOVector[ivec+27]);
					}
					ivec += 28;
					break;
				case SHDShell:	//normallized except for common 1/sqrt(4pi)
//					VectorSum = sqrt5*(sqrt3*(x*y*MOVector[ivec]+y*z*MOVector[ivec+1])+
//									   0.5*(3*z2-r2)*MOVector[ivec+2]+
//									   sqrt3*(x*z*MOVector[ivec+3]+0.5*(x2-y2)*MOVector[ivec+4]));
					ivec += 5;
					break;
				case SHFShell:
//					VectorSum = sqrt7*((sqrt5/sqrt(8.0))*(x*x2-3*x*y2)*MOVector[ivec]+
//									   (sqrt5*sqrt3*0.5)*(x2-y2)*z*MOVector[ivec+1]+
//									   (sqrt3/sqrt(8.0))*x*(5*z2-r2)*MOVector[ivec+2]+
//									   0.5*z*(5*z2-3*r2)*MOVector[ivec+3]+
//									   (sqrt3/sqrt(8.0))*y*(5*z2-r2)*MOVector[ivec+4]+
//									   (sqrt5*sqrt3)*x*y*z*MOVector[ivec+5]+
//									   (sqrt5/sqrt(8.0))*y*(3*x2-y2)*MOVector[ivec+6]);
					ivec += 7;
					break;
				case SHGShell:
//					VectorSum = 3*((sqrt5*sqrt7/8.0)*(x2*x2+y2*y2-6*x2*y2)*MOVector[ivec]+
//								   (sqrt5*sqrt7/sqrt(8.0))*(x2-3*y2)*x*z*MOVector[ivec+1]+
//								   (sqrt5/4)*(x2-y2)*(7*z2-r2)*MOVector[ivec+2]+
//								   (sqrt5/sqrt(8.0))*x*z*(7*z2-3*r2)*MOVector[ivec+3]+
//								   ((35*z2*z2-30*z2*r2+3*r2*r2)/8.0)*MOVector[ivec+4]+
//								   (sqrt5/sqrt(8.0))*y*z*(7*z2-3*r2)*MOVector[ivec+5]+
//								   (sqrt5/2)*x*y*(7*z2-r2)*MOVector[ivec+6]+
//								   (sqrt5*sqrt7/sqrt(8.0))*y*z*(3*x2-y2)*MOVector[ivec+7]+
//								   (sqrt5*sqrt7/2)*x*y*(x2-y2)*MOVector[ivec+8]);
					ivec += 9;
					break;
				case SHHShell:
				{
//					VectorSum = sqrt11*0.5*((sqrt9*sqrt7/(4.0*sqrt(2.0)))*(x5+5.0*x*y4-10.0*x3*y2)*MOVector[ivec]+
//											(sqrt5*sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*z*MOVector[ivec+1]+
//											(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(x3-3.0*x*y2)*(9*z2-r2)*MOVector[ivec+2]+
//											(sqrt7*sqrt5*sqrt3/2.0)*(x2-y2)*(3*z3-z*r2)*MOVector[ivec+3]+
//											(sqrt5*sqrt3/4.0)*x*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+4]+
//											((63*z5-70*z3*r2+15*z*r2*r2)/4.0)*MOVector[ivec+5]+
//											(sqrt5*sqrt3/4.0)*y*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+6]+
//											(sqrt7*sqrt5*sqrt3)*x*y*z*(3*z2-r2)*MOVector[ivec+7]+
//											(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(3.0*x2*y-y3)*(9*z2-r2)*MOVector[ivec+8]+
//											(sqrt5*sqrt7*sqrt9/4.0)*(x2*y-y3)*x*z*MOVector[ivec+9]+
//											(sqrt9*sqrt7/(4.0*sqrt(2.0)))*(5*x4*y-10.0*x2*y3+y5)*MOVector[ivec+10]);
					ivec += 11;
				}
					break;
				case SHIShell:
				{
//					float x3 = x*x2;
//					float x4 = x2*x2;
//					float x6 = x3*x3;
//					float y3 = y*y2;
//					float y4 = y2*y2;
//					float y6 = y3*y3;
//					float z3 = z*z2;
//					float z4 = z2*z2;
//					float z6 = z3*z3;
//					VectorSum = sqrt13*0.25*((sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*(x6-15.0*x4*y2+15*x2*y4-y6)*MOVector[ivec]+
//											 (sqrt7*sqrt9*sqrt11/sqrt(8.0))*x*z*(x4-10.0*x2*y2+5.0*y4)*z*MOVector[ivec+1]+
//											 (sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*(11*z2-r2)*MOVector[ivec+2]+
//											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(x3-3.0*x*y2)*MOVector[ivec+3]+
//											 (sqrt7*sqrt5*sqrt3/sqrt(32.0))*(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+4]+
//											 (sqrt7*sqrt3/2.0)*x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+5]+
//											 ((231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)/4.0)*MOVector[ivec+6]+
//											 (sqrt7*sqrt3/2.0)*y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+7]+
//											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*x*y*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+8]+
//											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(3*x2*y-y3)*MOVector[ivec+9]+
//											 (sqrt7*sqrt9)*x*y*(x2-y2)*(11*z2-r2)*MOVector[ivec+10]+
//											 (sqrt7*sqrt9*sqrt11/sqrt(8.0))*(y4+5*x4-10*x2*y2)*y*z*MOVector[ivec+11]+
//											 (sqrt11*sqrt7*sqrt3/sqrt(8.0))*x*y*(3*x4-10.0*x2*y2+3*y4)*MOVector[ivec+12]);
					ivec += 13;
				}
					break;
			}
	 
			nShell++;
		}
		if (((*atomScreen)[iatom])==0) {
//			atomList[numReducedAtoms] = Atoms[iatom].Position;
//			numReducedAtoms++;
//			atomList.push_back(Atoms[iatom].Position);
//			shellsPerAtom.push_back(shellpatom);
		}
	}*/
 
	
	float lGridMax = -1.0e20;
	float lGridMin = 1.0e20;
	float XGridValue, YGridValue, ZGridValue;
	long	iXPt, iYPt, iZPt;
	long n=xStart*(NumYGridPoints*NumZGridPoints);
	float * lGrid;
	lGrid = Grid.data();
	float PhaseChange = 1.0;
	if (GetPhaseChange()) PhaseChange = -1.0;
	
	float	x, y, z, x2, y2, z2, r2, VectorSum, expcr2, Amplitude=0.0;
//	long skipcount=0, issuecount=0, okcount=0;
	int NumPrims;
	XGridValue = Origin.x + xStart * XGridInc;
	for (iXPt=xStart; iXPt<xEnd; iXPt++) {
		//Note the percent done for MP tasks such that the progress dlog can be updated
		if (MPTask) *PercentDone = 100*(iXPt-xStart)/(xEnd-xStart);
		YGridValue = Origin.y;
		for (iYPt=0; iYPt<NumYGridPoints; iYPt++) {
			if (!MPTask) {
				//Give up the CPU and check for cancels if running cooperatively
				if (!lProgress->UpdateProgress(100*iXPt/xEnd)) {	//User canceled so clean things up and abort
					FreeGrid();
					return 0.0;
				}
			}
			else {
				long tempTime  = timer.Time();
				if ((tempTime - CheckTime) > 50) {
					CheckTime = tempTime;
					if ((WorkerThread::This())->TestDestroy()) {
						//Getting here means the caller has requested a cancel so exit
						return 0.0;
					}
				}
			}
			ZGridValue = Origin.z;
			for (iZPt=0; iZPt<NumZGridPoints; iZPt++) {
				//				lGrid[n] = PhaseChange * CalculateMOAmplitude(XGridValue, YGridValue, ZGridValue,
				//					Atoms, Basis, MOVector, NumAtoms,UseSphericalHarmonics());
//				lGrid[n] = PhaseChange * CalculateMOAmplitude2(XGridValue, YGridValue, ZGridValue,
//															   Atoms, Basis, MOVector, NumAtoms,
//															   atomScreen, shellScreen, UseSphericalHarmonics());
				
				//loop over the atoms/shells
				nShell=0;
				ivec=0;
				Amplitude=0.0;
				for (long iatom=0; iatom<atomList.size(); iatom++) {
					x = XGridValue - atomList[iatom].x*kAng2BohrConversion;
					y = YGridValue - atomList[iatom].y*kAng2BohrConversion;
					z = ZGridValue - atomList[iatom].z*kAng2BohrConversion;
					x2 = x*x;
					y2 = y*y;
					z2 = z*z;
					r2 = x2+y2+z2;
					for (long ishell=0; ishell<shellsPerAtom[iatom]; ishell++) {
						//Now multiply by the appropriate x, y, z factors
						switch (shellTypes[nShell]) {
							case LShell:
							case SHLShell:
								//The p part of the L shell must be handled seperately since it has two
								//normalization factors for the same shell
								VectorSum =	x*reducedVector[ivec+1]+y*reducedVector[ivec+2]+z*reducedVector[ivec+3];
								if (fabs(VectorSum) > kShellScreenThreshold) {
									NumPrims = Shells[shellIndex[nShell]].NumPrims;
									expcr2 = 0.0;
									for (long iprim=0; iprim<NumPrims; iprim++) {
										float exptemp = -r2*Shells[shellIndex[nShell]].Exponent[iprim];
										if (exptemp > kExpCutoff) {
											expcr2 += Shells[shellIndex[nShell]].NormCoef[iprim+NumPrims]*
											expf(exptemp);
										}
					//					float temp2 = expf(exptemp);
//										if (exptemp < -100.0){
//											skipcount++;
//											if (temp2< 1.0e-20) okcount++;
//										}
//										expcr2 += Shells[shellIndex[nShell]].NormCoef[iprim+NumPrims]*
//										expf(exptemp);
//										expf(-r2*Shells[shellIndex[nShell]].Exponent[iprim]);
									}
									Amplitude += expcr2*VectorSum;
								}
								VectorSum = reducedVector[ivec];
								ivec += 4;
								break;
							case SShell:
							case SHSShell:
								VectorSum = reducedVector[ivec];
								ivec += 1;
								break;
							case PShell:
							case SHPShell:
								VectorSum = x*reducedVector[ivec];
								VectorSum += y*reducedVector[ivec+1];
								VectorSum += z*reducedVector[ivec+2];
								ivec += 3;
								break;
							case DShell:
								VectorSum = x2*reducedVector[ivec];
								VectorSum += y2*reducedVector[ivec+1];
								VectorSum += z2*reducedVector[ivec+2];
								VectorSum += x*y*reducedVector[ivec+3];
								VectorSum += x*z*reducedVector[ivec+4];
								VectorSum += y*z*reducedVector[ivec+5];
								ivec += 6;
								break;
							case FShell:
								VectorSum = x*x2*reducedVector[ivec]+y*y2*reducedVector[ivec+1]+
								z*z2*reducedVector[ivec+2]+x2*y*reducedVector[ivec+3]+
															 x2*z*reducedVector[ivec+4]+x*y2*reducedVector[ivec+5]+
															 y2*z*reducedVector[ivec+6]+x*z2*reducedVector[ivec+7]+
															 y*z2*reducedVector[ivec+8]+x*y*z*reducedVector[ivec+9];
								ivec += 10;
								break;
							case GShell:
								VectorSum = x2*x2*reducedVector[ivec]+y2*y2*reducedVector[ivec+1]+
								z2*z2*reducedVector[ivec+2]+
								x*x2*y*reducedVector[ivec+3]+x*x2*z*reducedVector[ivec+4]+
								 x*y*y2*reducedVector[ivec+5]+y*y2*z*reducedVector[ivec+6]+
								 x*z*z2*reducedVector[ivec+7]+y*z*z2*reducedVector[ivec+8]+
								 x2*y2*reducedVector[ivec+9]+
												   x2*z2*reducedVector[ivec+10]+y2*z2*reducedVector[ivec+11]+
										x2*y*z*reducedVector[ivec+12]+x*y2*z*reducedVector[ivec+13]+
										x*y*z2*reducedVector[ivec+14];
								ivec += 15;
								break;
							case HShell:
								VectorSum = x*x2*x2*reducedVector[ivec]+y*y2*y2*reducedVector[ivec+1]+
								z*z2*z2*reducedVector[ivec+2]+
								x2*x2*y*reducedVector[ivec+3]+x2*x2*z*reducedVector[ivec+4]+
									   x*y2*y2*reducedVector[ivec+5]+y2*y2*z*reducedVector[ivec+6]+
									   x*z2*z2*reducedVector[ivec+7]+y*z2*z2*reducedVector[ivec+8]+
									   x*x2*y2*reducedVector[ivec+9]+
														 x*x2*z2*reducedVector[ivec+10]+x2*y2*y*reducedVector[ivec+11]+
														 y2*y*z2*reducedVector[ivec+12]+x2*z*z2*reducedVector[ivec+13]+
														 y2*z*z2*reducedVector[ivec+14]+
											  x*x2*y*z*reducedVector[ivec+15]+x*y*y2*z*reducedVector[ivec+16]+
											  x*y*z*z2*reducedVector[ivec+17]+
											  x2*y2*z*reducedVector[ivec+18]+x2*y*z2*reducedVector[ivec+19]+
															   x*y2*z2*reducedVector[ivec+20];
								ivec += 21;
								break;
							case IShell:
								VectorSum = x2*x2*x2*reducedVector[ivec]+y2*y2*y2*reducedVector[ivec+1]+
								z2*z2*z2*reducedVector[ivec+2]+
								x*x2*x2*y*reducedVector[ivec+3]+x*x2*x2*z*reducedVector[ivec+4]+
										x*y*y2*y2*reducedVector[ivec+5]+y*y2*y2*z*reducedVector[ivec+6]+
										x*z*z2*z2*reducedVector[ivec+7]+y*z*z2*z2*reducedVector[ivec+8]+
										x2*x2*y2*reducedVector[ivec+9]+x2*x2*z2*reducedVector[ivec+10]+
											   x2*y2*y2*reducedVector[ivec+11]+y2*y2*z2*reducedVector[ivec+12]+
											   x2*z2*z2*reducedVector[ivec+13]+y2*z2*z2*reducedVector[ivec+14]+
										x2*x2*y*z*reducedVector[ivec+15]+x*y2*y2*z*reducedVector[ivec+16]+
											   x*y*z2*z2*reducedVector[ivec+17]+
										x*x2*y*y2*reducedVector[ivec+18]+
															 x*x2*z*z2*reducedVector[ivec+19]+y*y2*z*z2*reducedVector[ivec+20]+
										x*x2*y2*z*reducedVector[ivec+21]+x*x2*y*z2*reducedVector[ivec+22]+
													 x2*y*y2*z*reducedVector[ivec+23]+x*y*y2*z2*reducedVector[ivec+24]+
													 x2*y*z*z2*reducedVector[ivec+25]+x*y2*z*z2*reducedVector[ivec+26]+
										x2*y2*z2*reducedVector[ivec+27];
								ivec += 28;
								break;
							case SHDShell:	//normallized except for common 1/sqrt(4pi)
								VectorSum = (x*y*reducedVector[ivec]+y*z*reducedVector[ivec+1])+
												   (3*z2-r2)*reducedVector[ivec+2]+
												   (x*z*reducedVector[ivec+3]+(x2-y2)*reducedVector[ivec+4]);
								ivec += 5;
								break;
							case SHFShell:
								VectorSum = (x*x2-3*x*y2)*reducedVector[ivec]+
											(x2-y2)*z*reducedVector[ivec+1]+
											x*(5*z2-r2)*reducedVector[ivec+2]+
											z*(5*z2-3*r2)*reducedVector[ivec+3]+
											y*(5*z2-r2)*reducedVector[ivec+4]+
											x*y*z*reducedVector[ivec+5]+
											y*(3*x2-y2)*reducedVector[ivec+6];
								ivec += 7;
								break;
							case SHGShell:
								VectorSum = (x2*x2+y2*y2-6*x2*y2)*reducedVector[ivec]+
											(x2-3*y2)*x*z*reducedVector[ivec+1]+
											(7*z2-r2)*reducedVector[ivec+2]+
											x*z*(7*z2-3*r2)*reducedVector[ivec+3]+
											((35*z2*z2-30*z2*r2+3*r2*r2))*reducedVector[ivec+4]+
											y*z*(7*z2-3*r2)*reducedVector[ivec+5]+
											x*y*(7*z2-r2)*reducedVector[ivec+6]+
											y*z*(3*x2-y2)*reducedVector[ivec+7]+
											x*y*(x2-y2)*reducedVector[ivec+8];
								ivec += 9;
								break;
							case SHHShell:
							{
								float x3 = x*x2;
								float x4 = x2*x2;
								float x5 = x2*x3;
								float y3 = y*y2;
								float y4 = y2*y2;
								float y5 = y2*y3;
								float z3 = z*z2;
								float z4 = z2*z2;
								float z5 = z2*z3;
								VectorSum = ((x5+5.0*x*y4-10.0*x3*y2)*reducedVector[ivec]+
											(x4-6.0*x2*y2+y4)*z*reducedVector[ivec+1]+
											(x3-3.0*x*y2)*(9*z2-r2)*reducedVector[ivec+2]+
											(x2-y2)*(3*z3-z*r2)*reducedVector[ivec+3]+
											x*(21*z4-14.0*z2*r2+r2*r2)*reducedVector[ivec+4]+
											(63*z5-70*z3*r2+15*z*r2*r2)*reducedVector[ivec+5]+
											y*(21*z4-14.0*z2*r2+r2*r2)*reducedVector[ivec+6]+
											x*y*z*(3*z2-r2)*reducedVector[ivec+7]+
											(3.0*x2*y-y3)*(9*z2-r2)*reducedVector[ivec+8]+
											(x2*y-y3)*x*z*reducedVector[ivec+9]+
											(5*x4*y-10.0*x2*y3+y5)*reducedVector[ivec+10]);
								ivec += 11;
							}
								break;
							case SHIShell:
							{
								float x3 = x*x2;
								float x4 = x2*x2;
								float x6 = x3*x3;
								float y3 = y*y2;
								float y4 = y2*y2;
								float y6 = y3*y3;
								float z3 = z*z2;
								float z4 = z2*z2;
								float z6 = z3*z3;
								VectorSum = ((x6-15.0*x4*y2+15*x2*y4-y6)*reducedVector[ivec]+
											x*z*(x4-10.0*x2*y2+5.0*y4)*z*reducedVector[ivec+1]+
											(x4-6.0*x2*y2+y4)*(11*z2-r2)*reducedVector[ivec+2]+
											z*(11*z2-3*r2)*(x3-3.0*x*y2)*reducedVector[ivec+3]+
											(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*reducedVector[ivec+4]+
											x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*reducedVector[ivec+5]+
											(231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)*reducedVector[ivec+6]+
											y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*reducedVector[ivec+7]+
											x*y*(33*z4-18.0*z2*r2+r2*r2)*reducedVector[ivec+8]+
											z*(11*z2-3*r2)*(3*x2*y-y3)*reducedVector[ivec+9]+
											x*y*(x2-y2)*(11*z2-r2)*reducedVector[ivec+10]+
											(y4+5*x4-10*x2*y2)*y*z*reducedVector[ivec+11]+
											x*y*(3*x4-10.0*x2*y2+3*y4)*reducedVector[ivec+12]);
								ivec += 13;
							}
								break;
						}
						//Only calculate the exponential if the vector is large enough
						if (fabs(VectorSum) > kShellScreenThreshold) {
							expcr2 = 0.0;
							//Form contracted exponential
							int index = shellIndex[nShell];
							for (long iprim=0; iprim<Shells[index].NumPrims; iprim++) {
								float exptemp = -r2*Shells[shellIndex[nShell]].Exponent[iprim];
								if (exptemp > kExpCutoff) {
									expcr2 += Shells[shellIndex[nShell]].NormCoef[iprim]*
									expf(exptemp);
								}
//								float temp2 = expf(exptemp);
//								if (exptemp < -100.0){
//									skipcount++;
//									if (temp2< 1.0e-20) okcount++;
//								}
//								expcr2 += Shells[index].NormCoef[iprim]*
//								expf(exptemp);
//								expf(-r2*Shells[index].Exponent[iprim]);
							}
							Amplitude += expcr2*VectorSum;
						}
						nShell++;
					}
				}
				lGrid[n] = Amplitude;
				lGridMax = std::max(lGridMax, lGrid[n]);
				lGridMin = std::min(lGridMin, lGrid[n]);
				n++;
				ZGridValue += ZGridInc;
			}
			YGridValue += YGridInc;
		}
		XGridValue += XGridInc;
	}
	lGridMax = std::max(lGridMax, fabs(lGridMin));
//	wxString foo;
//	foo << wxT(" CalculateGridStreamLined selftime for ") << (xEnd-xStart)*NumYGridPoints*NumZGridPoints <<
//	wxT(" points is ") << timer.Time() -selfTime;
//	wxLogMessage(foo);
//	foo.clear();
//	foo << "CalculateGridStreamLined possible exp skips " << skipcount << " out of total " << issuecount <<
//	" ok count " << okcount;
//	wxLogMessage(foo);
	return lGridMax;
}
