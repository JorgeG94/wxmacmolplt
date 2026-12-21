/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	TEDensity3DSurface.cpp

	Total electron density grid for the 3D surface and its worker threads.
	Split out of orbitals.cpp.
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


typedef struct TE3DGridData {
	TEDensity3DSurface *	Surf;
	long	xStart;
	long	xEnd;
	mpAtom *	Atoms;
	BasisSet *	Basis;
	float	*	Vectors;
	float	*	VectorsB;
	float	*	OccupancyA;
	float	*	OccupancyB;
	float	*	AOVector;
	long		NumOccupiedAlphaOrbs;
	long		NumOccupiedBetaOrbs;
	long		NumAtoms;
	std::atomic<long>		PercentDone;
	float		GridMax;
} TE3DGridData;
//derive a class from WorkerThread that we will use to create the child threads
class TED3DThread : public WorkerThread {
public:
	TED3DThread(TE3DGridData * data);
	virtual void * Entry();
	
	long GetPercentDone(void) const {return myData->PercentDone;};
	float GetGridMax(void) const {return myData->GridMax;};
	
	TE3DGridData * myData;
};
TED3DThread::TED3DThread(TE3DGridData * data) {
	myData = data;
}
void * TED3DThread::Entry() {
	myData->GridMax = myData->Surf->CalculateGrid(myData->xStart, myData->xEnd, myData->Atoms, myData->Basis,
								myData->Vectors, myData->VectorsB, myData->OccupancyA, myData->OccupancyB,
								myData->AOVector, myData->NumOccupiedAlphaOrbs,
								myData->NumOccupiedBetaOrbs, myData->NumAtoms, NULL, &(myData->PercentDone),
								true);
	myData->PercentDone = 100;
	return NULL;
}

float TEDensity3DSurface::CalculateGrid(long xStart, long xEnd, mpAtom * Atoms, BasisSet * Basis,
			float * Vectors, float * VectorsB, float * OccupancyA, float * OccupancyB, float * AOVector,
			long NumOccupiedAlphaOrbs, long NumOccupiedBetaOrbs, long NumAtoms, Progress * lProgress,
			std::atomic<long> * PercentDone, bool MPTask) {
	float lGridMax = -1.0e20;
	float lGridMin = 1.0e20;
	float XGridValue, YGridValue, ZGridValue;
	long	iXPt, iYPt, iZPt;
	long NumBasisFuncs = Basis->GetNumBasisFuncs(false);
	long n=xStart*(NumYGridPoints*NumZGridPoints);
	float * lGrid;
	StopWatch timer;
	long CheckTime = timer.Time();
	lGrid = Grid.data();

	for (iXPt=xStart; iXPt<xEnd; iXPt++) {
		//From the global index, not accumulated: the value must not depend on where a thread slice starts
		XGridValue = Origin.x + iXPt * XGridInc;
			//Note the percent done for MP tasks such that the progress dlog can be updated
		YGridValue = Origin.y;
		for (iYPt=0; iYPt<NumYGridPoints; iYPt++) {
			if (!MPTask) {
					//Give up the CPU and check for cancels
				if (!lProgress->UpdateProgress(100*iXPt/xEnd)) {	//User canceled so clean things up and abort
					FreeGrid();
					return 0.0;
				}
			} else {
				*PercentDone = 100*((iXPt-xStart)*NumYGridPoints + iYPt)/((xEnd-xStart)*NumYGridPoints);
			}
			ZGridValue = Origin.z;
			for (iZPt=0; iZPt<NumZGridPoints; iZPt++) {
					//First calculate the ampiltude of each AO at the current grid point
				CalculateAOAmplitudeVector(XGridValue, YGridValue, ZGridValue,
					Atoms, Basis, AOVector, NumAtoms);
				
					float *MOVector, Density, Sum;
					long MONum;
				Sum = 0.0;
				if (NumOccupiedAlphaOrbs) {
					for (MONum=0; MONum<NumOccupiedAlphaOrbs; MONum++) {
						MOVector = &(Vectors[NumBasisFuncs*MONum]);
						Density = 0.0;
						for (long ivec=0; ivec<NumBasisFuncs; ivec++)
							Density += MOVector[ivec]*AOVector[ivec];
						Sum += Density*Density*OccupancyA[MONum];
					}
				}
				if (OccupancyB) {
					for (MONum=0; MONum<NumOccupiedBetaOrbs; MONum++) {
						MOVector = &(VectorsB[NumBasisFuncs*MONum]);
						Density = 0.0;
						for (long ivec=0; ivec<NumBasisFuncs; ivec++)
							Density += MOVector[ivec]*AOVector[ivec];
						Sum += Density*Density*OccupancyB[MONum];
					}
				}
				lGrid[n] = Sum;
				lGridMax = std::max(lGridMax, lGrid[n]);
				lGridMin = std::min(lGridMin, lGrid[n]);
				n++;
				ZGridValue += ZGridInc;
				if (MPTask) {
					long tempTime  = timer.Time();
					if ((tempTime - CheckTime) > 50) {
						CheckTime = tempTime;
						if ((WorkerThread::This())->TestDestroy()) {
							//Getting here means the caller has requested a cancel so exit
							return 0.0;
							//		Exit();	//Exit gracefully exits the thread
						}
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
void TEDensity3DSurface::CalculateMOGrid(MoleculeData *lData, Progress * lProgress) {
	Frame *	lFrame = lData->GetCurrentFramePtr();
	if (lFrame->Orbs.size() <= 0) return;
	//Invalid choice of an orbital set. Compare as signed: the default of -1
	//must not convert to a huge unsigned value.
	if (OrbSet >= (long) lFrame->Orbs.size()) return;
	if (OrbSet < 0) {	//pick a default set: the first one with occupied orbitals
		for (long i=0; i<(long) lFrame->Orbs.size(); i++) {
			if (lFrame->Orbs[i]->getNumOccupiedAlphaOrbitals() > 0) {
				OrbSet = i;
				break;
			}
		}
		if (OrbSet < 0) return;
	}

	SetupGridParameters(lFrame);	//Define the 3D volume

		//allocate the memory needed for the grid
	long		NumPoints = NumXGridPoints*NumYGridPoints*NumZGridPoints;

	if (!Grid.empty() && ((long) Grid.size() != NumPoints)) FreeGrid();
	if (Grid.empty()) {
			//Attempt to allocate memory for the 3D grid
		AllocateGrid(NumPoints);
	}
		//If the memory allocation failed the MO calculation can not be done
	if (Grid.empty()) return;
		//If sufficient memory is available then setup pointers for fast local use
	float * lGrid;
	lGrid = Grid.data();
		//Get the appropriate MO vector
	BasisSet * Basis = lData->GetBasisSet();
	long NumBasisFuncs = Basis->GetNumBasisFuncs(false);
	OrbitalRec	*MOs=NULL;

	MOs = lFrame->Orbs[OrbSet];	//Need to allow selection
 
	if (MOs==NULL) {	//Invalid orbitals set choice, free memory and return
		FreeGrid();
		return;
	}
	float		*OccupancyA=NULL, *OccupancyB=NULL, *Vectors=NULL, *VectorsB=NULL;
	std::vector<float> tempOccA, tempOccB;	//own the computed occupations on every exit path
		//The occupations are never empty so that data() is a non-null pointer, as new float[0] was:
		//a UHF density with no beta electrons still passes a (zero length) beta occupation.
	const size_t numOccA = static_cast<size_t>(std::max(MOs->NumOccupiedAlphaOrbs, 1L));
	const size_t numOccB = static_cast<size_t>(std::max(MOs->NumOccupiedBetaOrbs, 1L));
	if (MOs->getOrbitalWavefunctionType() == RHF) {
		tempOccA.assign(numOccA, 2.0f);
		OccupancyA = tempOccA.data();
		Vectors = DataOrNull(MOs->Vectors);
	} else if (MOs->getOrbitalWavefunctionType() == ROHF) {
		tempOccA.assign(numOccA, 1.0f);
		for (long i=0; i<MOs->NumOccupiedAlphaOrbs; i++) {
			if (i<MOs->NumOccupiedBetaOrbs) tempOccA[static_cast<size_t>(i)]=2.0;
			else tempOccA[static_cast<size_t>(i)]=1.0;
		}
		OccupancyA = tempOccA.data();
		Vectors = DataOrNull(MOs->Vectors);
	} else if ((MOs->getOrbitalWavefunctionType() == UHF)&&(MOs->getOrbitalType() != NaturalOrbital)) {
		tempOccA.assign(numOccA, 1.0f);
		tempOccB.assign(numOccB, 1.0f);
		OccupancyA = tempOccA.data();
		OccupancyB = tempOccB.data();
		Vectors = DataOrNull(MOs->Vectors);
		VectorsB = DataOrNull(MOs->VectorsB);
//	} else if ((MOs->getOrbitalWavefunctionType() == MCSCF)||(MOs->getOrbitalWavefunctionType() == RHFMP2)||
//			   ((MOs->getOrbitalWavefunctionType() == UHF)&&(MOs->getOrbitalType() == NaturalOrbital))) {
	} else {
		OccupancyA = DataOrNull(MOs->OrbOccupation);
		Vectors = DataOrNull(MOs->Vectors);
	}
	if ((Vectors == NULL)||(OccupancyA == NULL)) {
		FreeGrid();
		return;
	}
		//Store the Grid mins and incs at the beginning of the grid
	GridMax = -1.0e20;
		if (WorkerThread::GetCPUCount() > 1) {
		int myCPUCount = WorkerThread::ThreadsFor(NumXGridPoints);
		//Ok we have multiple CPUs so create a worker thread for each CPU and split up the grid calculation
			//not sure if this is needed. It appears the default is 1?
//		wxThread::SetConcurrency(myCPUCount);

		std::vector<TE3DGridData> DataPtrs(myCPUCount);
		std::vector<std::vector<float> > AOVectors(myCPUCount, std::vector<float>(NumBasisFuncs));	//one scratch vector per thread
		int i;
		WorkerThreadGroup myThreads;	//declared after everything the threads read: stops them first
		long start=0;
		for (i=0; i<myCPUCount; i++) {
			DataPtrs[i].Surf = this;
			DataPtrs[i].AOVector = AOVectors[i].data();
			DataPtrs[i].xStart = start;
			start = WorkerThread::SliceEnd(NumXGridPoints, i, myCPUCount);
			DataPtrs[i].xEnd = start;
			DataPtrs[i].Atoms = lFrame->Atoms.data();
			DataPtrs[i].Basis = Basis;
			DataPtrs[i].Vectors = Vectors;
			DataPtrs[i].VectorsB = VectorsB;
			DataPtrs[i].OccupancyA = OccupancyA;
			DataPtrs[i].OccupancyB = OccupancyB;
			DataPtrs[i].NumOccupiedAlphaOrbs = MOs->NumOccupiedAlphaOrbs;
			DataPtrs[i].NumOccupiedBetaOrbs = MOs->NumOccupiedBetaOrbs;
			DataPtrs[i].NumAtoms = lFrame->GetNumAtoms();
			DataPtrs[i].PercentDone = 0;
			
			//Create the actual thread
			//and fire it off, note my class is always a joinable thread so we will wait on it eventually
			myThreads.Start(std::make_unique<TED3DThread>(&(DataPtrs[i])));
		}

		long NumTasksRunning=myCPUCount;
		long	TotalPercent;
		while (NumTasksRunning > 0) {
			TotalPercent = 0;
			for (i=0; i<myCPUCount; i++) {
				TotalPercent += DataPtrs[i].PercentDone;
				if (myThreads.Get(i) != NULL) {
					if (! myThreads.Get(i)->IsAlive()) {
						//The thread is terminating
						myThreads.Finish(i);
						GridMax = std::max(GridMax, DataPtrs[i].GridMax);
						NumTasksRunning --;
					}
				}
			}
			TotalPercent /= myCPUCount;
			//Give up the CPU and check for cancels
			if (!lProgress->UpdateProgress(TotalPercent)) {	//User canceled so clean things up and abort
				for (i=0; i<myCPUCount; i++) {
					if (myThreads.Get(i) != NULL) {
						//The docs seem to indicate that Wait causes a thread to terminate,
						//however this does not seem to be true. Wait appears to have the 
						//expected semantics that it blocks until the thread exits. Delete
						//appears to be what is needed.
						myThreads.Cancel(i);
						NumTasksRunning --;
					}
				}
				GridMax = 1.0;
				FreeGrid();
			} else {
				MilliSleep(100);
			}
		}
		
	} else
	{
		std::atomic<long> junk;	//just a placeholder when cooperative task
		std::vector<float> AOVector(static_cast<size_t>(NumBasisFuncs));
		GridMax = CalculateGrid(0,NumXGridPoints,lFrame->Atoms.data(),  Basis,
			Vectors, VectorsB, OccupancyA, OccupancyB, AOVector.data(),
			MOs->NumOccupiedAlphaOrbs, MOs->NumOccupiedBetaOrbs, lFrame->GetNumAtoms(), lProgress, &junk, false);
	}
		//Unlock the grid handle and return
	Origin *= kBohr2AngConversion;
	XGridInc *= kBohr2AngConversion;
	YGridInc *= kBohr2AngConversion;
	ZGridInc *= kBohr2AngConversion;
}
