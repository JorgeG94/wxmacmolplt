/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	MEP.cpp
	Molecular Electrostatic Potential calculations
	Adapted from GAMESS by BMB 10/1997
	bug fixes and MEP surface code moved here by BMB 1/1998
	Removed Mac window dependancies BMB 4/1998
	Fixed MP stack size problem in MEP3D surfaces BMB 9/2000
*/

#include "Globals.h"
#include "GlobalExceptions.h"
#include "Progress.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BasisSet.h"
#include "RysPolynomial.h"
#include "GaussHermite.h"
#include "SurfaceTypes.h"
#include "WorkerThread.h"
#include <iostream>
#include <algorithm>

extern long			gNumProcessors;

//Clearly there is some work needed to support H and I functions
//Some is dimensions and powers. Looks like Root6 in RysPol has been completely redone as well, though
//that might not be necessary. Some expansion for the number of roots is needed.

constexpr int kMaxShellType = 6;			// 0 index, 6 gives I shell
constexpr int kMaxAngularMomentumSum = 84;	//s-g functions - 1+3+6+10+15+21(h)+(28(I)
class AngularIndeces {
	public:
		short	x[kMaxAngularMomentumSum], y[kMaxAngularMomentumSum], z[kMaxAngularMomentumSum];
		AngularIndeces();
};

//setup arrays of x, y, z powers for each angular momenta (through g)
AngularIndeces::AngularIndeces() {
	for (long i=0; i<kMaxAngularMomentumSum; i++)
		x[i] = y[i] = z[i] = 0;
	x[1] = y[2] = z[3] = 1;	//P x, y, z
	x[4] = y[5] = z[6] = 2;	//D x2, y2, z2
	x[7] = x[8] = y[7] = y[9] = z[8] = z[9] = 1;//D xy,xz,yz
	x[10] = y[11] = z[12] = 3;	//F x3, y3, z3
	x[13] = x[14] = y[15] = y[16] = z[17] = z[18] = 2;//F x2y, x2z, xy2, y2z, xz2, yz2, xyz
	x[15] = x[17] = x[19] = y[13] = y[18] = y[19] = z[14] = z[16] = z[19] = 1;
	x[20] = y[21] = z[22] = 4;	//G x4, y4, z4
	x[23] = x[24] = y[25] = y[26] = z[27] = z[28] = 3;	//G x3y, x3z, xy3, y3z, xz3, yz3
	x[29] = x[30] = x[32] =	//G x2y2, x2z2, y2z2, x2yz, xy2z, xyz2
		y[29] = y[31] = y[33] = z[30] = z[31] = z[34] = 2;
	x[25] = x[27] = x[33] = x[34] = y[23] = y[28] = y[32] = y[34] =
		z[24] = z[26] = z[32] = z[33] = 1;
	x[35] = y[36] = z[37] = 5;	//H x5, y5, z5
	x[38] = x[39] = y[40] = y[41] = z[42] = z[43] = 4; //H x4y, x4z, xy4, y4z, xz4, yz4
	y[38] = z[39] = x[40] = z[41] = x[42] = y[43] = 1;
	x[44] = x[45] = y[46] = y[47] = z[48] = z[49] = 3; //H x3y2, x3z2, x2y3, y3z2, x2z3, y2z3
	y[44] = z[45] = x[46] = z[47] = x[48] = y[49] = 2;
	x[50] = y[51] = z[52] = 3;	//H x3yz, xy3z, xyz3
	y[50] = z[50] = x[51] = z[51] = x[52] = y[52] = 1;
	x[53] = y[53] = x[54] = z[54] = y[55] = z[55] = 2;	//H x2y2z, x2yz2, xy2z2
	z[53] = y[54] = x[55] = 1;
	x[56] = y[57] = z[58] = 6;	//I x6, y6, z6
	x[59] = x[60] = y[61] = y[62] = z[63] = z[64] = 5;	//I x5y, x5z, xy5, y5z, xz5, yz5
	y[59] = z[60] = x[61] = z[62] = x[63] = y[64] = 1;
	x[65] = x[66] = y[67] = y[68] = z[69] = z[70] = 4;	//I x4y2, x4z2, x2y4, y4z2, x2z4, y2z4
	y[65] = z[66] = x[67] = z[68] = x[69] = y[70] = 2;
	x[71] = y[72] = z[73] = 4;	//I x4yz, xy4z, xyz4
	y[71] = z[71] = x[72] = z[72] = x[73] = y[73] = 1;
	x[74] = y[74] = x[75] = z[75] = y[76] = z[76] = 3;	//I x3y3, x3z3, y3z3
	x[77] = x[78] = y[79] = y[80] = z[81] = z[82] = 3;	//I x3y2z, x3yz2, x2y3z, xy3z2, x2yz3, xy2z3
	y[77] = z[78] = x[79] = z[80] = x[81] = y[82] = 2;
	z[77] = y[78] = z[79] = x[80] = y[81] = x[82] = 1;
	x[83] = y[83] = z[83] = 2;	//I x2y2z2
}
//NOTE: This routine assumes that the atomic coordinates are in Angstroms and are thus
//converted to Bohr when used.
void MEP2DSurface::CalculateMOGrid(MoleculeData *lData, Progress * lProgress) {
	long		NumPoints = NumGridPoints*NumGridPoints;
	GaussHermiteData	GHData;

//ProfilerClear();
//ProfilerSetStatus(1);
	InitGaussHermite(&GHData);	//setup the Gauss-Hermite roots and weights data

	Frame *	lFrame = lData->GetCurrentFramePtr();
	BasisSet * Basis = lData->GetBasisSet();
	AODensity * TotalAODensity = lFrame->GetAODensity(Basis, OrbSet);

	if ((!Grid.empty() && ((long) Grid.size() != NumPoints))||!TotalAODensity) {
		FreeGrid();
	}

	if (Grid.empty()) {
			//Attempt to allocate memory for the 2D grid
		AllocateGrid(NumPoints);
	}
		//If the memory allocation failed the MO calculation can not be done
	if (Grid.empty()||(TotalAODensity==NULL)) return;
		//If sufficient memory is available then setup pointers for fast local use
	float * lGrid;
	lGrid = Grid.data();
		//Store the Grid mins and incs at the beginning of the grid
	GridMax = -1.0e20;
	GridMin = 1.0e20;
		//loop over the plotting grid in the x, y, and z directions
	long n=0;
	float XGridValue, YGridValue, ZGridValue, junk1, junk2;
	CPoint3D	lOrigin, lXInc, lYInc;

	lOrigin = Origin * kAng2BohrConversion;
	lXInc = XInc * kAng2BohrConversion;
	lYInc = YInc * kAng2BohrConversion;
	for (long iXPt=0; iXPt<NumGridPoints; iXPt++) {
			//Give up the CPU and check for cancels
		if (!lProgress->UpdateProgress(100*iXPt/NumGridPoints)) {	//User canceled so clean things up and abort
			FreeGrid();
			return;
		}

		XGridValue = lOrigin.x + iXPt*lXInc.x;
		YGridValue = lOrigin.y + iXPt*lXInc.y;
		ZGridValue = lOrigin.z + iXPt*lXInc.z;
		for (long iYPt=0; iYPt<NumGridPoints; iYPt++) {
			lGrid[n] = lFrame->CalculateMEP(XGridValue, YGridValue, ZGridValue,
				Basis, TotalAODensity, &GHData, &junk1, &junk2);
			
			GridMax = std::max(GridMax, lGrid[n]);
			GridMin = std::min(GridMin, lGrid[n]);
			n++;
			XGridValue += lYInc.x;
			YGridValue += lYInc.y;
			ZGridValue += lYInc.z;
		}
	}
//ProfilerSetStatus(0);
//ProfilerDump("\pMEP profile");
}
typedef struct MEP3DGridData {
	MEP3DSurface *	Surf;
	long	xStart;
	long	xEnd;
	Frame *	lFrame;
	BasisSet *	Basis;
	AODensity	*	TotalAODensity;
	GaussHermiteData *	GHData;
	std::atomic<long>		PercentDone;
	float		GridMax;
} MEP3DGridData;
//derive a class from WorkerThread that we will use to create the child threads
class MEP3DThread : public WorkerThread {
public:
	MEP3DThread(MEP3DGridData * data);
	virtual void * Entry();
	
	long GetPercentDone(void) const {return myData->PercentDone;};
	float GetGridMax(void) const {return myData->GridMax;};
	
	MEP3DGridData * myData;
};
MEP3DThread::MEP3DThread(MEP3DGridData * data) {
	myData = data;
}
void * MEP3DThread::Entry() {
	myData->GridMax = myData->Surf->CalculateGrid(myData->xStart, myData->xEnd, myData->lFrame, myData->Basis,
												  myData->TotalAODensity, myData->GHData,
												  NULL, &(myData->PercentDone), true);
	myData->PercentDone = 100;
	return NULL;
}
typedef MEP3DThread * MEP3DThreadPtr;

float MEP3DSurface::CalculateGrid(long xStart, long xEnd, Frame * lFrame, BasisSet * Basis,
			AODensity * TotalAODensity, GaussHermiteData * GHData,
			Progress * lProgress, std::atomic<long> * PercentDone, bool MPTask) {
	float lGridMax = -1.0e20, junk1, junk2;
	float lGridMin = 1.0e20;
	float XGridValue, YGridValue, ZGridValue;
	long	iXPt, iYPt, iZPt;
	long n=xStart*(NumYGridPoints*NumZGridPoints);
	float * lGrid = Grid.data();

	for (iXPt=xStart; iXPt<xEnd; iXPt++) {
		//From the global index, not accumulated: the value must not depend on where a thread slice starts
		XGridValue = Origin.x + iXPt * XGridInc;
			//Note the percent done for MP tasks such that the progress dlog can be updated
		if (MPTask) *PercentDone = 100*(iXPt-xStart)/(xEnd-xStart);
		YGridValue = Origin.y;
		for (iYPt=0; iYPt<NumYGridPoints; iYPt++) {
			if (!MPTask) {
					//Give up the CPU and check for cancels
				if (!lProgress->UpdateProgress(100*iXPt/xEnd)) {	//User canceled so clean things up and abort
					FreeGrid();
					return 0.0;
				}
			}
			ZGridValue = Origin.z;
			for (iZPt=0; iZPt<NumZGridPoints; iZPt++) {
				lGrid[n] = lFrame->CalculateMEP(XGridValue, YGridValue, ZGridValue,
					Basis, TotalAODensity, GHData, &junk1, &junk2);
				lGridMax = std::max(lGridMax, lGrid[n]);
				lGridMin = std::min(lGridMin, lGrid[n]);
				n++;
				ZGridValue += ZGridInc;
				if (MPTask) {
					if ((WorkerThread::This())->TestDestroy()) {
						//Getting here means the caller has requested a cancel so exit
						return 0.0;
						//		Exit();	//Exit gracefully exits the thread
					}
				}
			}
			YGridValue += YGridInc;
		}
	}
	lGridMax = std::max(lGridMax, fabs(lGridMin));
	return lGridMax;
}
//Generates a 3D grid over the specified MO in the plane specified.
//NOTE: This routine assumes that the atomic coordinates are in Angstroms and are thus
//converted to Bohr when used.
void MEP3DSurface::CalculateMEPGrid(MoleculeData *lData, Progress * lProgress) {
	GaussHermiteData	GHData;

	InitGaussHermite(&GHData);	//setup the Gauss-Hermite roots and weights data

	Frame *	lFrame = lData->GetCurrentFramePtr();
	BasisSet * Basis = lData->GetBasisSet();
	AODensity * TotalAODensity = lFrame->GetAODensity(Basis, OrbSet);
	if (!TotalAODensity) throw MemoryError();

	SetupGridParameters(lFrame);	//Define the 3D volume

		//allocate the memory needed for the grid
	long		NumPoints = NumXGridPoints*NumYGridPoints*NumZGridPoints;

	if (!Grid.empty() && ((long) Grid.size() != NumPoints)) FreeGrid();
	if (Grid.empty()) {
			//Attempt to allocate memory for the 2D grid
		AllocateGrid(NumPoints);
	}
		//If the memory allocation failed the MO calculation can not be done
	if (Grid.empty()) return;
		//If sufficient memory is available then setup pointers for fast local use
	float * lGrid;
	lGrid = Grid.data();
		//Get the appropriate MO vector
		//Store the Grid mins and incs at the beginning of the grid
	GridMax = -1.0e20;
		if (WorkerThread::GetCPUCount() > 1) {
			int myCPUCount = WorkerThread::ThreadsFor(NumXGridPoints);
			//Ok we have multiple CPUs so create a worker thread for each CPU and split up the grid calculation
			//not sure if this is needed. It appears the default is 1?
			//		wxThread::SetConcurrency(myCPUCount);
			
			MEP3DGridData * DataPtrs = new MEP3DGridData[myCPUCount];
			//Clear pointers in case allocation fails and I need to delete part of them
			int i;
			MEP3DThreadPtr * myThreads = new MEP3DThreadPtr[myCPUCount];
			long start=0;
			for (i=0; i<myCPUCount; i++) {
				DataPtrs[i].Surf = this;
				DataPtrs[i].xStart = start;
				start = WorkerThread::SliceEnd(NumXGridPoints, i, myCPUCount);
				DataPtrs[i].xEnd = start;
				DataPtrs[i].lFrame = lFrame;
				DataPtrs[i].Basis = Basis;
				DataPtrs[i].TotalAODensity = TotalAODensity;
				DataPtrs[i].GHData = &GHData;
				DataPtrs[i].PercentDone = 0;
				
				//Create the actual thread
				myThreads[i] = new MEP3DThread(&(DataPtrs[i]));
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
			delete [] myThreads;
		} else
		{
		std::atomic<long> junk;	//just a placeholder when cooperative task
		GridMax = CalculateGrid(0,NumXGridPoints,lFrame,  Basis,
			TotalAODensity, &GHData, lProgress, &junk, false);
	}
		//Unlock the grid handle and return
	Origin *= kBohr2AngConversion;
	XGridInc *= kBohr2AngConversion;
	YGridInc *= kBohr2AngConversion;
	ZGridInc *= kBohr2AngConversion;
}
typedef struct TED3DSurfGridData {
	Surf3DBase *	Surf;
	MoleculeData *			MolData;
	AODensity *				TotalDensity;
	long					xStart;
	long					xEnd;
	std::atomic<long>					PercentDone;
	GaussHermiteData *		GHData;
	float *					grid;
	CPoint3D *				Contour;
} TED3DSurfGridData;
//derive a class from WorkerThread that we will use to create the child threads
class TEDMEP3DThread : public WorkerThread {
public:
	TEDMEP3DThread(TED3DSurfGridData * data);
	virtual void * Entry();
	
	long GetPercentDone(void) const {return myData->PercentDone;};
	
	TED3DSurfGridData * myData;
};
TEDMEP3DThread::TEDMEP3DThread(TED3DSurfGridData * data) {
	myData = data;
}
void * TEDMEP3DThread::Entry() {
	myData->Surf->CalculateSurfaceValuesGrid(myData->MolData, NULL, myData->TotalDensity, 
											 myData->xStart, myData->xEnd, myData->GHData,
											 myData->grid, myData->Contour, 
											 &(myData->PercentDone), true);
	myData->PercentDone = 100;
	return NULL;
}
typedef TEDMEP3DThread * TEDMEP3DThreadPtr;

void Surf3DBase::CalculateSurfaceValues(MoleculeData *lData, Progress * lProgress) {
	GaussHermiteData	GHData;

	if (ContourHndl.empty()) return;
	MeshChanged();	// per-vertex values are rewritten below (also on the early returns)
	InitGaussHermite(&GHData);	//setup the Gauss-Hermite roots and weights data

	Frame *	lFrame = lData->GetCurrentFramePtr();
	BasisSet * Basis = lData->GetBasisSet();
	AODensity * TotalAODensity = lFrame->GetAODensity(Basis, OrbSet);

	if ((!List.empty() && ((long) List.size() != NumVertices))||!TotalAODensity)
		FreeList();

	if (List.empty()) {
			//Attempt to allocate memory for the psuedo 2D grid
		AllocateList(NumVertices);
	}
		//If the memory allocation failed the MO calculation can not be done
	if (List.empty()) return;
		//If sufficient memory is available then setup pointers for fast local use
		float * lGrid;
		CPoint3D * Contour;
	lGrid = List.data();
	Contour = ContourHndl.data();
	
	if (WorkerThread::GetCPUCount() > 1) {
		int myCPUCount = WorkerThread::ThreadsFor(NumVertices);
		//Ok we have multiple CPUs so create a worker thread for each CPU and split up the grid calculation
		//not sure if this is needed. It appears the default is 1?
		//		wxThread::SetConcurrency(myCPUCount);
		
		TED3DSurfGridData * DataPtrs = new TED3DSurfGridData[myCPUCount];
		int i;
		TEDMEP3DThreadPtr * myThreads = new TEDMEP3DThreadPtr[myCPUCount];
		long start=0;
		for (i=0; i<myCPUCount; i++) {
			DataPtrs[i].Surf = this;
			DataPtrs[i].MolData = lData;
			DataPtrs[i].TotalDensity = TotalAODensity;
			DataPtrs[i].xStart = start;
			start = WorkerThread::SliceEnd(NumVertices, i, myCPUCount);
			DataPtrs[i].xEnd = start;
			DataPtrs[i].GHData = &GHData;
			DataPtrs[i].grid = lGrid;
			DataPtrs[i].Contour = Contour;
			DataPtrs[i].PercentDone = 0;
			
			//Create the actual thread
			myThreads[i] = new TEDMEP3DThread(&(DataPtrs[i]));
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
				FreeList();
			} else {
				MilliSleep(100);
			}
		}
		
		delete [] DataPtrs;
		delete[] myThreads;
	} else
	{
		std::atomic<long> PercentDone;
		CalculateSurfaceValuesGrid(lData, lProgress, TotalAODensity, 0, NumVertices,
							   &GHData, lGrid, Contour, &PercentDone, false);
	}
	MeshChanged();	// the values are complete now
}
void Surf3DBase::CalculateSurfaceValuesGrid(MoleculeData * lData, Progress * lProgress,
													AODensity * TotalAODensity, long start, long end,
													GaussHermiteData * GHData, float * lGrid,
													CPoint3D * Contour, std::atomic<long> * PercentDone, bool MPTask) {
	Frame *	lFrame = lData->GetCurrentFramePtr();
	BasisSet * Basis = lData->GetBasisSet();
	StopWatch timer;
	long CheckTime = timer.Time();
	//Store the Grid mins and incs at the beginning of the grid
	//loop over the plotting grid in the x, y, and z directions
	float XGridValue, YGridValue, ZGridValue, junk1, junk2;
	long backpoint = 0;
	for (long iPt=start; iPt<end; iPt++) {
		*PercentDone = 100*(iPt-start)/(end-start);
		if ((backpoint > 30)&&(lProgress != NULL)) {
			//Give up the CPU and check for cancels
			if (!lProgress->UpdateProgress(*PercentDone)) {	//User canceled so clean things up and abort
				FreeList();
				return;
			}
			backpoint = 0;
		}
		
		XGridValue = Contour[iPt].x*kAng2BohrConversion;	//Contour values must be converted to bohrs
		YGridValue = Contour[iPt].y*kAng2BohrConversion;
		ZGridValue = Contour[iPt].z*kAng2BohrConversion;
		
		lGrid[iPt] = lFrame->CalculateMEP(XGridValue, YGridValue, ZGridValue,
										  Basis, TotalAODensity, GHData, &junk1, &junk2);
		backpoint++;
		if (MPTask) {
			long tempTime  = timer.Time();
			if ((tempTime - CheckTime) > 50) {
				CheckTime = tempTime;
				if ((WorkerThread::This())->TestDestroy()) {
					//Getting here means the caller has requested a cancel so exit
					return;
				}
			}
		}
	}
}

constexpr int kMaxShellTypeCubed = (kMaxShellType+1)*(kMaxShellType+1)*(kMaxShellType+1);
constexpr int kMaxAngFuncSquare = 28*28;	//Arrays dimensioned as the square of the max number of angular functions
										// 28 is for max of I functions
//Calculates the MEP value at the specified x,y,z coordinate
float Frame::CalculateMEP(float X_value, float Y_value, float Z_value,
		BasisSet *Basis, AODensity * TotalAODensity, GaussHermiteData * GHData,
		float * ElectronicMEP, float * NuclearMEP) {
	double	ElectronicPotential=0.0, NuclearPotential=0.0;	//results of the MEP calculation
	long	iatom, jatom, iprim, jprim, iroot, ijx[kMaxAngFuncSquare], ijy[kMaxAngFuncSquare], ijz[kMaxAngFuncSquare],
			iang, jang, jmax, ij,nn, mm, NumJPrims, JPrimMax, TotalIShells, TotalJShells,
			nx, ny, nz, in, jn, li, lj;
	double	xi, yi, zi, xj, yj, zj, r2, temp;
	double	xin[kMaxShellTypeCubed], yin[kMaxShellTypeCubed], zin[kMaxShellTypeCubed],
			wint[kMaxAngFuncSquare], dij[kMaxAngFuncSquare];
	Root	RysRoots;
	GaussHermiteIntegral	GHInt;
	AngularIndeces AngIndex;
	std::vector<BasisShell> & Shells = Basis->Shells;
	float * Density = TotalAODensity->GetDensityArray();
	long * DensityIndex = TotalAODensity->GetDensityIndex();
	short * DensityCheck = TotalAODensity->GetDensityCheck();
	std::vector<long> & NuclearCharge = Basis->NuclearCharge;

	double Pi212= 1.1283791670955;

	TotalIShells = -1;
	long CheckIndex = -1;
	for (iatom=0; iatom < GetNumAtoms(); iatom++) {
		if (iatom >= Basis->MapLength) continue;
		xi = Atoms[iatom].Position.x*kAng2BohrConversion;
		yi = Atoms[iatom].Position.y*kAng2BohrConversion;
		zi = Atoms[iatom].Position.z*kAng2BohrConversion;
		GHInt.xi = xi;
		GHInt.yi = yi;
		GHInt.zi = zi;
		const ShellRange iShells = Basis->AtomShells(iatom);
		for (long ishell=iShells.first; ishell<=iShells.last; ishell++) {
			TotalIShells ++;
			long Lishell = Shells[ishell].GetShellType();
			long NumIFuncs = Shells[ishell].GetNumFuncs(false);
			long IAngMin = Shells[ishell].GetAngularStart(false);
			long IAngMax = IAngMin + NumIFuncs;
			long iprimMax = Shells[ishell].GetNumPrimitives();
				//IAngMin is subtracted because it is added back later when the index is used
			long LocIindex = DensityIndex[TotalIShells] - IAngMin;
			
			TotalJShells = -1;
			for (jatom=0; jatom <= iatom; jatom++) {
				xj = Atoms[jatom].Position.x*kAng2BohrConversion;
				yj = Atoms[jatom].Position.y*kAng2BohrConversion;
				zj = Atoms[jatom].Position.z*kAng2BohrConversion;
				GHInt.xj = xj;
				GHInt.yj = yj;
				GHInt.zj = zj;
				r2 = (xi-xj)*(xi-xj) + (yi-yj)*(yi-yj) + (zi-zj)*(zi-zj);
				const ShellRange jShells = Basis->AtomShells(jatom);
				long jShellMax = jShells.last;
				if (iatom == jatom) jShellMax = ishell;
				for (long jshell=jShells.first; jshell<=jShellMax; jshell++) {
					TotalJShells ++;
					bool IequalsJ = (iatom == jatom) && (ishell == jshell);
					long Ljshell = Shells[jshell].GetShellType();
					long NumJFuncs = Shells[jshell].GetNumFuncs(false);
					long JAngMin = Shells[jshell].GetAngularStart(false);
					long JAngMax = JAngMin + NumJFuncs;
						//JAngMin is subtracted because it is added back later when the index is used
					long LocJindex = DensityIndex[TotalJShells]-JAngMin;
		//Attempt to screen based on the density
					CheckIndex ++;
					if ( ! DensityCheck[CheckIndex]) continue;

					NumJPrims = JPrimMax = Shells[jshell].GetNumPrimitives();
					
					RysRoots.nRoots = (Lishell + Ljshell)/2 + 1;

					ij=0;
					jmax = JAngMax;
					for (iang=IAngMin; iang<IAngMax; iang++) {
						nx = (kMaxShellType+1)*AngIndex.x[iang];
						ny = (kMaxShellType+1)*AngIndex.y[iang];
						nz = (kMaxShellType+1)*AngIndex.z[iang];

						if (IequalsJ) jmax = iang+1;
						for (jang=JAngMin; jang<jmax; jang++) {
							ijx[ij] = nx + AngIndex.x[jang];
							ijy[ij] = ny + AngIndex.y[jang];
							ijz[ij] = nz + AngIndex.z[jang];
							ij++;
						}
					}
					for (iprim=0; iprim<kMaxAngFuncSquare; iprim++) wint[iprim]=0.0;

					for (iprim=0; iprim<iprimMax; iprim++) {
						float Ai = Shells[ishell].Exponent[iprim];

						if (IequalsJ) JPrimMax = iprim+1;
						for (jprim=0; jprim<JPrimMax; jprim++) {
							float Aj = Shells[jshell].Exponent[jprim];
							
							double AiAj = Ai + Aj;
							double OneDAiAj = 1.0/AiAj;
							double Fi = Pi212 * OneDAiAj;

							double AAx = (Ai*xi + Aj*xj);
							double AAy = (Ai*yi + Aj*yj);
							double AAz = (Ai*zi + Aj*zj);

							double Ax = AAx*OneDAiAj;
							double Ay = AAy*OneDAiAj;
							double Az = AAz*OneDAiAj;

							temp = Ai*Aj*r2*OneDAiAj;
								//skip products with exponentials smaller than exp^-46 (GAMESS default)
							if (temp > 46.0) continue;
							double ExpFactor = Fi*exp(-temp);
							bool Double = IequalsJ && (iprim != jprim);
							nn=0;
							jmax = JAngMax;
							double DensityFactorI, DensityFactorJ;
									//Compute the primitive coefficient factors
							for (iang=IAngMin; iang<IAngMax; iang++) {
								if (IAngMin == iang)
									DensityFactorI = ExpFactor * Shells[ishell].NormCoef[iprim];
								else if ((iang == 1) && (NumIFuncs == 4))
									DensityFactorI = ExpFactor * Shells[ishell].NormCoef[iprim+iprimMax];
	//Angular normalization factors are applied already in the AO density
								if (IequalsJ) jmax = iang+1;
								for (jang=JAngMin; jang<jmax; jang++) {
									if (JAngMin == jang) {
										DensityFactorJ = DensityFactorI * Shells[jshell].NormCoef[jprim];
										if (Double) {
											if (jang != 0 || iang == 0) DensityFactorJ += DensityFactorJ;
											else DensityFactorJ += Shells[ishell].NormCoef[iprim]*
												Shells[jshell].NormCoef[jprim+NumJPrims]*ExpFactor;
										}
									} else if ((jang == 1) && (NumJFuncs == 4)) {
										DensityFactorJ = DensityFactorI * Shells[jshell].NormCoef[jprim+NumJPrims];
										if (Double) DensityFactorJ += DensityFactorJ;
									}

									dij[nn] = DensityFactorJ;
									nn++;
								}
							}

							RysRoots.x = AiAj *((Ax-X_value)*(Ax-X_value) + (Ay-Y_value)*(Ay-Y_value) + (Az-Z_value)*(Az-Z_value));
							if (RysRoots.nRoots <= 3) Root123(&RysRoots);
							else if (RysRoots.nRoots == 4) Root4(&RysRoots);
							else if (RysRoots.nRoots == 5) Root5(&RysRoots);
							else Root6(&RysRoots);

							mm=0;
							for (iroot=0; iroot<RysRoots.nRoots; iroot++) {
								double UU = AiAj*RysRoots.root[iroot];
								double WW = RysRoots.weight[iroot];
								double tt = 1.0/(AiAj+UU);

								GHInt.T = sqrt(tt);
								GHInt.x0 = (AAx + UU*X_value)*tt;
								GHInt.y0 = (AAy + UU*Y_value)*tt;
								GHInt.z0 = (AAz + UU*Z_value)*tt;

								in = mm;
								for (iang=0; iang<=Lishell; iang++) {
									GHInt.NumI = iang;
									for (jang=0; jang<=Ljshell; jang++) {
										jn = in+jang;
										GHInt.NumJ = jang;
										DoGaussHermite(GHData, &GHInt);

										xin[jn] = GHInt.xIntegral;
										yin[jn] = GHInt.yIntegral;
										zin[jn] = GHInt.zIntegral * WW;
									}
									in += (kMaxShellType+1);
								}
								mm += ((kMaxShellType+1)*(kMaxShellType+1));
							}	//Loop over orbital products
							for (iang=0; iang<ij; iang++) {
								nx = ijx[iang];
								ny = ijy[iang];
								nz = ijz[iang];
								double sum = 0.0;
								mm = 0;
								for (iroot=0; iroot<RysRoots.nRoots; iroot++) {
									sum += xin[nx+mm] * yin[ny+mm] * zin[nz+mm];
									mm += ((kMaxShellType+1)*(kMaxShellType+1));
								}
								wint[iang] += sum*dij[iang];
							}
						}
					}	//End of primitive loops
					long index = 0;
					double dw;
					jmax = JAngMax;
					temp = 0.0;
					for (iang=IAngMin; iang<IAngMax; iang++) {
						li = LocIindex + iang;
						in = li*(li+1)/2;
						if (IequalsJ) jmax = iang+1;
						for (jang=JAngMin; jang<jmax; jang++) {
							lj = LocJindex + jang;
							dw = Density[lj + in]*wint[index];
							if (li != lj) dw += dw;
							temp += dw;
							index ++;
						}
					}
					ElectronicPotential -= temp;
				}
			}
		}	//now for the nuclear contribution
		xi -= X_value;
		yi -= Y_value;
		zi -= Z_value;
		r2 = sqrt(xi*xi + yi*yi + zi*zi);
		if (r2 > 0.001) NuclearPotential += NuclearCharge[iatom] / r2;
	}
	*ElectronicMEP = ElectronicPotential;
	*NuclearMEP = NuclearPotential;
	return (ElectronicPotential + NuclearPotential);
}
void AODensity::SetupMemory(long NumBasisFunctions) {
	DensityArray.clear();
	IndexArray.clear();
	DensityCheckArray.clear();
	if (NumBasisFunctions > 0) {
		const size_t triangle = (size_t) ((NumBasisFunctions*(NumBasisFunctions+1))/2);
		DensityArray.resize(triangle);
		IndexArray.resize((size_t) NumBasisFunctions);
		DensityCheckArray.resize(triangle);
		Dimension = NumBasisFunctions;
	}
}
AODensity * OrbitalRec::GetAODensity(BasisSet * lBasis, long NumAtoms) {
	if (!TotalAODensity) {
		long lNumBasisFunctions = lBasis->GetNumBasisFuncs(false);
		TotalAODensity = std::make_unique<AODensity>();
		{
			TotalAODensity->SetupMemory(lNumBasisFunctions);
			GetAODensityMatrix(TotalAODensity->GetDensityArray(), NumOccupiedAlphaOrbs,
				NumOccupiedBetaOrbs, lNumBasisFunctions);
			lBasis->GetShellIndexArray(TotalAODensity->GetDensityIndex());

			std::vector<BasisShell> & Shells = lBasis->Shells;
			float * Density = TotalAODensity->GetDensityArray();
			long * DensityIndex = TotalAODensity->GetDensityIndex();
			short * DensityCheck = TotalAODensity->GetDensityCheck();
			long iatom, jatom, TotalJShells, iang, jang, li, in, lj, jmax;
			double	DensityFactorI, DensityFactorJ;
			long CheckIndex=0;
			long TotalIShells = -1;
			double sqrt3 = sqrt(3.0);
			double onedsqrt3 = 1/sqrt3;
			double sqrt5 = sqrt(5.0);
			double sqrt7 = sqrt(7.0);
			double sqrt11 = sqrt(11.0);
			for (iatom=0; iatom < NumAtoms; iatom++) {
				if (iatom >= lBasis->MapLength) continue;
				const ShellRange iShells = lBasis->AtomShells(iatom);
				for (long ishell=iShells.first; ishell<=iShells.last; ishell++) {
					TotalIShells ++;
	//				long Lishell = Shells[ishell].GetShellType();
					long NumIFuncs = Shells[ishell].GetNumFuncs(false);
					long IAngMin = Shells[ishell].GetAngularStart(false);
					long IAngMax = IAngMin + NumIFuncs;
						//IAngMin is subtracted because it is added back later when the index is used
					long LocIindex = DensityIndex[TotalIShells] - IAngMin;
					
					TotalJShells = -1;
					for (jatom=0; jatom <= iatom; jatom++) {
						const ShellRange jShells = lBasis->AtomShells(jatom);
						long jShellMax = jShells.last;
						if (iatom == jatom) jShellMax = ishell;
						for (long jshell=jShells.first; jshell<=jShellMax; jshell++) {
							TotalJShells ++;
							bool IequalsJ = (iatom == jatom) && (ishell == jshell);
	//						long Ljshell = Shells[jshell].GetShellType();
							long NumJFuncs = Shells[jshell].GetNumFuncs(false);
							long JAngMin = Shells[jshell].GetAngularStart(false);
							long JAngMax = JAngMin + NumJFuncs;
								//JAngMin is subtracted because it is added back later when the index is used
							long LocJindex = DensityIndex[TotalJShells]-JAngMin;
				//Attempt to screen based on the density
							short	NonZeroShells=0;
							jmax = JAngMax;
							for (iang=IAngMin; iang<IAngMax; iang++) {
								if (IAngMin == iang)
									DensityFactorI = 1.0;
								if (iang >= (IAngMin+3)) {
									switch (iang) {	//properly normalize d, f, and g's
										case 7:
										case 19:
										case 32:
										case 50:	//H shell func 15 - x3yz
										case 65:	//I shell func 10 - x4y2
										case 71:	//I shell func 16 - x4yz
											DensityFactorI *= sqrt3;
										break;
										case 13:
										case 77:	//I shell func 22 - x3y2z
											DensityFactorI *= sqrt5;
										break;
										case 23:
											DensityFactorI *= sqrt7;
										break;
										case 29:
										case 53:	//H shell func 18 - x2y2z
										case 83:	//I shell func 27 - x2y2z2
											DensityFactorI *= sqrt5*onedsqrt3;
										break;
										case 38:
											DensityFactorI *= 3.0;	//sqrt(9) - H shell func 4, x4y
											break;
										case 44:
											DensityFactorI *= sqrt7*onedsqrt3; //H shell 10, x3y2
											break;
										case 59:	//I shell func 4 - x5y
											DensityFactorI *= sqrt11;
											break;
										case 74:	//I shell func 18 - x3y3
											DensityFactorI *= sqrt7/(sqrt3*sqrt5);
											break;
									}
								}
								li = LocIindex + iang;
								in = li*(li+1)/2;
								if (IequalsJ) jmax = iang+1;
								for (jang=JAngMin; jang<jmax; jang++) {
									lj = LocJindex + jang;
									if (JAngMin == jang) 
										DensityFactorJ = DensityFactorI;
									if (jang >= (JAngMin+3)) {
										switch (jang) {	//properly normalize d, f, and g's
											case 7:
											case 19:
											case 32:
											case 50:	//H shell func 15 - x3yz
											case 65:	//I shell func 10 - x4y2
											case 71:	//I shell func 16 - x4yz
												DensityFactorJ *= sqrt3;
											break;
											case 13:
											case 77:	//I shell func 22 - x3y2z
												DensityFactorJ *= sqrt5;
											break;
											case 23:
												DensityFactorJ *= sqrt7;
											break;
											case 29:
											case 53:	//H shell func 18 - x2y2z
											case 83:	//I shell func 27 - x2y2z2
												DensityFactorJ *= sqrt5*onedsqrt3;
											break;
											case 38:
												DensityFactorJ *= 3.0;	//sqrt(9) - H shell func 4, x4y
												break;
											case 44:
												DensityFactorJ *= sqrt7*onedsqrt3; //H shell 10, x3y2
												break;
											case 59:	//I shell func 4 - x5y
												DensityFactorJ *= sqrt11;
												break;
											case 74:	//I shell func 18 - x3y3
												DensityFactorJ *= sqrt7/(sqrt3*sqrt5);
												break;
										}
									}
									Density[lj+in] *= DensityFactorJ;
									if (fabs(Density[lj+in]) > 0.0001) NonZeroShells++;
								}
							}
							DensityCheck[CheckIndex] = NonZeroShells;
							CheckIndex++;
						}
					}
				}
			}

		}
	}
	return TotalAODensity.get();
}

void OrbitalRec::GetAODensityMatrix(float * AODensityArray, long NumOccAlpha, long NumOccBeta,
		long NumBasisFuncs) const {
	long	n, i, j, m;

	if (!AODensityArray) throw MemoryError();	//Memory must be allocated by the caller
	const float	*OccupancyA=NULL, *OccupancyB=NULL;
	float	*LocalOccA=NULL, *LocalOccB=NULL;	//computed occupations, owned here
	bool OccMemIsLocal = false;
	OccupancyA = DataOrNull(OrbOccupation);
	OccupancyB = DataOrNull(OrbOccupationB);
	const float * AlphaVectors = DataOrNull(Vectors);
	const float * BetaVectors = DataOrNull(VectorsB);
	if (OrbOccupation.empty()) {
		if (BaseWavefunction == RHF) {
			LocalOccA = new float[NumOccAlpha];
			for (i=0; i<NumOccAlpha; i++) LocalOccA[i]=2.0;
			OccupancyA = LocalOccA;
			OccMemIsLocal = true;
		} else if (BaseWavefunction == ROHF) {
			LocalOccA = new float[NumOccAlpha];
			for (i=0; i<NumOccAlpha; i++) {
				if (i<NumOccBeta) LocalOccA[i]=2.0;
				else LocalOccA[i]=1.0;
			}
			OccupancyA = LocalOccA;
			OccMemIsLocal = true;
		} else if ((BaseWavefunction == UHF)&&(OrbitalType != NaturalOrbital)) {
			LocalOccA = new float[NumOccAlpha];
			for (i=0; i<NumOccAlpha; i++) LocalOccA[i]=1.0;
			LocalOccB = new float[NumOccBeta];
			for (i=0; i<NumOccBeta; i++) LocalOccB[i]=1.0;
			OccupancyA = LocalOccA;
			OccupancyB = LocalOccB;
			OccMemIsLocal = true;
		}
	}
	if (!OccupancyA) throw MemoryError();
		//clear the AO density array
	n=0;
	for (i=0; i<NumBasisFuncs; i++) {
		for (j=0; j<=i; j++) {
			AODensityArray[n]=0.0;
			n++;
		}
	}

	for (m=0; m<NumOccAlpha; m++) {
		n=0;
		for (i=0; i<NumBasisFuncs; i++) {
			for (j=0; j<=i; j++) {
				AODensityArray[n] += AlphaVectors[i+m*NumBasisFuncs]*OccupancyA[m]*AlphaVectors[j+m*NumBasisFuncs];
				n++;
			}
		}
	}
	if (((BaseWavefunction == UHF)&&(OrbitalType != NaturalOrbital))||OccupancyB) {
		if (!OccupancyB) throw MemoryError();
		for (m=0; m<NumOccBeta; m++) {
			n=0;
			for (i=0; i<NumBasisFuncs; i++) {
				for (j=0; j<=i; j++) {
					AODensityArray[n] += BetaVectors[i+m*NumBasisFuncs]*OccupancyB[m]*BetaVectors[j+m*NumBasisFuncs];
					n++;
				}
			}
		}
	}
		//delete memory if it was allocated above
	if (OccMemIsLocal) {
		delete[] LocalOccA;
		delete[] LocalOccB;
	}
}

