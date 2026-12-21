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
	std::atomic<long>		PercentDone;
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
	std::vector<float> aoVector;	//owns the unit vector of the AO case, freed on every exit path
	if (UseAOs()) {	//Use AOs
		MOs = (OrbitalRec *) 1;
		aoVector.assign(NumBasisFuncs, 0.0f);
		aoVector[PlotOrb] = 1.0;	//Set the desired AO to 1
		MOVector = aoVector.data();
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
			
			std::vector<Orb3DGridData> DataPtrs(myCPUCount);
			int i;
			std::vector<Orb3DThreadPtr> myThreads(myCPUCount, NULL);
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
			
		} else
		{
//			StopWatch timer;
//			long CheckTime = timer.Time();
//			long selfTime = CheckTime;
			std::atomic<long> junk;	//just a placeholder, not used for cooperative tasks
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
		//Convert the grid values to Angstroms
	Origin *= kBohr2AngConversion;
	XGridInc *= kBohr2AngConversion;
	YGridInc *= kBohr2AngConversion;
	ZGridInc *= kBohr2AngConversion;
}
float Orb3DSurface::CalculateGrid(long xStart, long xEnd, const mpAtom * const Atoms, const BasisSet * const Basis,
		const float * const MOVector, long NumAtoms, Progress * lProgress, std::atomic<long> * PercentDone, 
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

	for (iXPt=xStart; iXPt<xEnd; iXPt++) {
		//From the global index, not accumulated: the value must not depend on where a thread slice starts
		XGridValue = Origin.x + iXPt * XGridInc;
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
	}
	lGridMax = std::max(lGridMax, fabs(lGridMin));
//	wxString foo;
//	foo << wxT(" CalculateGrid sefltime for ") << (xEnd-xStart)*NumYGridPoints*NumZGridPoints <<
//	wxT(" points is ") << timer.Time() -selfTime;
//	wxLogMessage(foo);
	return lGridMax;
}
namespace {

// The shell loop of the grid fill works on the "reduced" MO vector that
// SetupMOScreens builds: the coefficients of the shells that matter, already
// multiplied by the normalisation factors of the angular functions. Below are
// the kernels, one per angular momentum, that contract those coefficients
// with the angular functions at one point. x, y, z are relative to the atom.
// The summation order and the float and double mixing of every kernel are
// part of the numerical result: do not "tidy" an expression.

// An s function, or the s part of an L shell.
inline float AngularSShell(const float * c) {
	return c[0];
}

// A p function.
inline float AngularPShell(float x, float y, float z, const float * c) {
	float VectorSum = x*c[0];
	VectorSum += y*c[1];
	VectorSum += z*c[2];
	return VectorSum;
}

// The p part of an L shell (c points at its three p coefficients). It is one
// expression where a p shell adds up in steps: keep it that way.
inline float AngularLPart(float x, float y, float z, const float * c) {
	return x*c[0]+y*c[1]+z*c[2];
}

// Cartesian d: xx yy zz xy xz yz (the coefficients are pre-scaled by SetupMOScreens)
inline float AngularDShell(float x, float y, float z, float x2, float y2, float z2, const float * c) {
	float VectorSum = x2*c[0];
	VectorSum += y2*c[1];
	VectorSum += z2*c[2];
	VectorSum += x*y*c[3];
	VectorSum += x*z*c[4];
	VectorSum += y*z*c[5];
	return VectorSum;
}

// Cartesian f
inline float AngularFShell(float x, float y, float z, float x2, float y2, float z2, const float * c) {
	float VectorSum = x*x2*c[0]+y*y2*c[1]+
		z*z2*c[2]+x2*y*c[3]+
		x2*z*c[4]+x*y2*c[5]+
		y2*z*c[6]+x*z2*c[7]+
		y*z2*c[8]+x*y*z*c[9];
	return VectorSum;
}

// Cartesian g
inline float AngularGShell(float x, float y, float z, float x2, float y2, float z2, const float * c) {
	float VectorSum = x2*x2*c[0]+y2*y2*c[1]+
		z2*z2*c[2]+
		x*x2*y*c[3]+x*x2*z*c[4]+
		x*y*y2*c[5]+y*y2*z*c[6]+
		x*z*z2*c[7]+y*z*z2*c[8]+
		x2*y2*c[9]+
		x2*z2*c[10]+y2*z2*c[11]+
		x2*y*z*c[12]+x*y2*z*c[13]+
		x*y*z2*c[14];
	return VectorSum;
}

// Cartesian h
inline float AngularHShell(float x, float y, float z, float x2, float y2, float z2, const float * c) {
	float VectorSum = x*x2*x2*c[0]+y*y2*y2*c[1]+
		z*z2*z2*c[2]+
		x2*x2*y*c[3]+x2*x2*z*c[4]+
		x*y2*y2*c[5]+y2*y2*z*c[6]+
		x*z2*z2*c[7]+y*z2*z2*c[8]+
		x*x2*y2*c[9]+
		x*x2*z2*c[10]+x2*y2*y*c[11]+
		y2*y*z2*c[12]+x2*z*z2*c[13]+
		y2*z*z2*c[14]+
		x*x2*y*z*c[15]+x*y*y2*z*c[16]+
		x*y*z*z2*c[17]+
		x2*y2*z*c[18]+x2*y*z2*c[19]+
		x*y2*z2*c[20];
	return VectorSum;
}

// Cartesian i
inline float AngularIShell(float x, float y, float z, float x2, float y2, float z2, const float * c) {
	float VectorSum = x2*x2*x2*c[0]+y2*y2*y2*c[1]+
		z2*z2*z2*c[2]+
		x*x2*x2*y*c[3]+x*x2*x2*z*c[4]+
		x*y*y2*y2*c[5]+y*y2*y2*z*c[6]+
		x*z*z2*z2*c[7]+y*z*z2*z2*c[8]+
		x2*x2*y2*c[9]+x2*x2*z2*c[10]+
		x2*y2*y2*c[11]+y2*y2*z2*c[12]+
		x2*z2*z2*c[13]+y2*z2*z2*c[14]+
		x2*x2*y*z*c[15]+x*y2*y2*z*c[16]+
		x*y*z2*z2*c[17]+
		x*x2*y*y2*c[18]+
		x*x2*z*z2*c[19]+y*y2*z*z2*c[20]+
		x*x2*y2*z*c[21]+x*x2*y*z2*c[22]+
		x2*y*y2*z*c[23]+x*y*y2*z2*c[24]+
		x2*y*z*z2*c[25]+x*y2*z*z2*c[26]+
		x2*y2*z2*c[27];
	return VectorSum;
}

// Spherical harmonic d (normalised except for the common 1/sqrt(4pi))
inline float AngularSHDShell(float x, float y, float z, float x2, float y2, float z2, float r2, const float * c) {
	float VectorSum = (x*y*c[0]+y*z*c[1])+
		(3*z2-r2)*c[2]+
		(x*z*c[3]+(x2-y2)*c[4]);
	return VectorSum;
}

// Spherical harmonic f
inline float AngularSHFShell(float x, float y, float z, float x2, float y2, float z2, float r2, const float * c) {
	float VectorSum = (x*x2-3*x*y2)*c[0]+
		(x2-y2)*z*c[1]+
		x*(5*z2-r2)*c[2]+
		z*(5*z2-3*r2)*c[3]+
		y*(5*z2-r2)*c[4]+
		x*y*z*c[5]+
		y*(3*x2-y2)*c[6];
	return VectorSum;
}

// Spherical harmonic g
inline float AngularSHGShell(float x, float y, float z, float x2, float y2, float z2, float r2, const float * c) {
	float VectorSum = (x2*x2+y2*y2-6*x2*y2)*c[0]+
		(x2-3*y2)*x*z*c[1]+
		(7*z2-r2)*c[2]+
		x*z*(7*z2-3*r2)*c[3]+
		((35*z2*z2-30*z2*r2+3*r2*r2))*c[4]+
		y*z*(7*z2-3*r2)*c[5]+
		x*y*(7*z2-r2)*c[6]+
		y*z*(3*x2-y2)*c[7]+
		x*y*(x2-y2)*c[8];
	return VectorSum;
}

// Spherical harmonic h
inline float AngularSHHShell(float x, float y, float z, float x2, float y2, float z2, float r2, const float * c) {
	float x3 = x*x2;
	float x4 = x2*x2;
	float x5 = x2*x3;
	float y3 = y*y2;
	float y4 = y2*y2;
	float y5 = y2*y3;
	float z3 = z*z2;
	float z4 = z2*z2;
	float z5 = z2*z3;
	float VectorSum = ((x5+5.0*x*y4-10.0*x3*y2)*c[0]+
		(x4-6.0*x2*y2+y4)*z*c[1]+
		(x3-3.0*x*y2)*(9*z2-r2)*c[2]+
		(x2-y2)*(3*z3-z*r2)*c[3]+
		x*(21*z4-14.0*z2*r2+r2*r2)*c[4]+
		(63*z5-70*z3*r2+15*z*r2*r2)*c[5]+
		y*(21*z4-14.0*z2*r2+r2*r2)*c[6]+
		x*y*z*(3*z2-r2)*c[7]+
		(3.0*x2*y-y3)*(9*z2-r2)*c[8]+
		(x2*y-y3)*x*z*c[9]+
		(5*x4*y-10.0*x2*y3+y5)*c[10]);
	return VectorSum;
}

// Spherical harmonic i
inline float AngularSHIShell(float x, float y, float z, float x2, float y2, float z2, float r2, const float * c) {
	float x3 = x*x2;
	float x4 = x2*x2;
	float x6 = x3*x3;
	float y3 = y*y2;
	float y4 = y2*y2;
	float y6 = y3*y3;
	float z3 = z*z2;
	float z4 = z2*z2;
	float z6 = z3*z3;
	float VectorSum = ((x6-15.0*x4*y2+15*x2*y4-y6)*c[0]+
		x*z*(x4-10.0*x2*y2+5.0*y4)*z*c[1]+
		(x4-6.0*x2*y2+y4)*(11*z2-r2)*c[2]+
		z*(11*z2-3*r2)*(x3-3.0*x*y2)*c[3]+
		(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*c[4]+
		x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*c[5]+
		(231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)*c[6]+
		y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*c[7]+
		x*y*(33*z4-18.0*z2*r2+r2*r2)*c[8]+
		z*(11*z2-3*r2)*(3*x2*y-y3)*c[9]+
		x*y*(x2-y2)*(11*z2-r2)*c[10]+
		(y4+5*x4-10*x2*y2)*y*z*c[11]+
		x*y*(3*x4-10.0*x2*y2+3*y4)*c[12]);
	return VectorSum;
}

// The contracted radial part of a shell: the sum over its primitives of
// coef[iprim]*exp(-exponent*r2), skipping primitives below the cutoff.
inline float ContractedExp(const BasisShell & shell, const float * coef, float r2) {
	float expcr2 = 0.0;
	for (long iprim=0; iprim<shell.NumPrims; iprim++) {
		float exptemp = -r2*shell.Exponent[iprim];
		if (exptemp > kExpCutoff) {
			expcr2 += coef[iprim]*expf(exptemp);
		}
	}
	return expcr2;
}

// The number of reduced MO coefficients of a shell type, 0 for a type that has none.
inline int ShellCoefCount(int type) {
	switch (type) {
		case LShell: case SHLShell: return 4;
		case SShell: case SHSShell: return 1;
		case PShell: case SHPShell: return 3;
		case DShell: return 6;
		case FShell: return 10;
		case GShell: return 15;
		case HShell: return 21;
		case IShell: return 28;
		case SHDShell: return 5;
		case SHFShell: return 7;
		case SHGShell: return 9;
		case SHHShell: return 11;
		case SHIShell: return 13;
	}
	return 0;
}

// The angular part of one shell at a point; c points at the shell's reduced
// coefficients. Leaves VectorSum alone for a type that is not handled.
inline void ShellAngular(int type, float x, float y, float z, float x2, float y2, float z2, float r2,
								const float * c, float & VectorSum) {
	switch (type) {
		case LShell:
		case SHLShell:
		case SShell:
		case SHSShell:
			VectorSum = AngularSShell(c);
			break;
		case PShell:
		case SHPShell:
			VectorSum = AngularPShell(x, y, z, c);
			break;
		case DShell:
			VectorSum = AngularDShell(x, y, z, x2, y2, z2, c);
			break;
		case FShell:
			VectorSum = AngularFShell(x, y, z, x2, y2, z2, c);
			break;
		case GShell:
			VectorSum = AngularGShell(x, y, z, x2, y2, z2, c);
			break;
		case HShell:
			VectorSum = AngularHShell(x, y, z, x2, y2, z2, c);
			break;
		case IShell:
			VectorSum = AngularIShell(x, y, z, x2, y2, z2, c);
			break;
		case SHDShell:
			VectorSum = AngularSHDShell(x, y, z, x2, y2, z2, r2, c);
			break;
		case SHFShell:
			VectorSum = AngularSHFShell(x, y, z, x2, y2, z2, r2, c);
			break;
		case SHGShell:
			VectorSum = AngularSHGShell(x, y, z, x2, y2, z2, r2, c);
			break;
		case SHHShell:
			VectorSum = AngularSHHShell(x, y, z, x2, y2, z2, r2, c);
			break;
		case SHIShell:
			VectorSum = AngularSHIShell(x, y, z, x2, y2, z2, r2, c);
			break;
	}
}

// The amplitude of the MO at one grid point: the sum over the atoms and over
// the shells of each atom of the contracted radial part times the angular part.
inline float PointAmplitude(float XGridValue, float YGridValue, float ZGridValue,
								   const std::vector<CPoint3D> & atomList, const std::vector<BasisShell> & Shells,
								   const std::vector<float> & reducedVector, const std::vector<int> & shellTypes,
								   const std::vector<int> & shellIndex, const std::vector<short> & shellsPerAtom) {
	float	x, y, z, x2, y2, z2, r2, VectorSum = 0.0, expcr2, Amplitude=0.0;
	int nShell = 0, ivec=0;
	for (long iatom=0; iatom<atomList.size(); iatom++) {
		x = XGridValue - atomList[iatom].x*kAng2BohrConversion;
		y = YGridValue - atomList[iatom].y*kAng2BohrConversion;
		z = ZGridValue - atomList[iatom].z*kAng2BohrConversion;
		x2 = x*x;
		y2 = y*y;
		z2 = z*z;
		r2 = x2+y2+z2;
		for (long ishell=0; ishell<shellsPerAtom[iatom]; ishell++) {
			const int type = shellTypes[nShell];
			const BasisShell & shell = Shells[shellIndex[nShell]];
			const float * c = reducedVector.data() + ivec;
			if (type == LShell || type == SHLShell) {
				//The p part of the L shell must be handled seperately since it has two
				//normalization factors for the same shell
				VectorSum = AngularLPart(x, y, z, c+1);
				if (fabs(VectorSum) > kShellScreenThreshold) {
					expcr2 = ContractedExp(shell, shell.NormCoef.data()+shell.NumPrims, r2);
					Amplitude += expcr2*VectorSum;
				}
			}
			ShellAngular(type, x, y, z, x2, y2, z2, r2, c, VectorSum);
			ivec += ShellCoefCount(type);
			//Only calculate the exponential if the vector is large enough
			if (fabs(VectorSum) > kShellScreenThreshold) {
				expcr2 = ContractedExp(shell, shell.NormCoef.data(), r2);
				Amplitude += expcr2*VectorSum;
			}
			nShell++;
		}
	}
	return Amplitude;
}

}	//namespace

float Orb3DSurface::CalculateGridStreamlined(long xStart, long xEnd, const std::vector<CPoint3D> & atomList, const BasisSet * const Basis,
								  const std::vector<float> & reducedVector, long /*NumAtoms*/, Progress * lProgress, std::atomic<long> * PercentDone,
											 const std::vector<int> * const /*atomScreen*/, const std::vector<int> * const /*shellScreen*/, const std::vector<int> & shellTypes, const std::vector<int> & shellIndex, const std::vector<short> & shellsPerAtom, bool MPTask) {
	StopWatch timer;
	long CheckTime = timer.Time();
	const std::vector<BasisShell> & Shells=Basis->Shells;

	float lGridMax = -1.0e20;
	float lGridMin = 1.0e20;
	float XGridValue, YGridValue, ZGridValue;
	long	iXPt, iYPt, iZPt;
	long n=xStart*(NumYGridPoints*NumZGridPoints);
	float * lGrid;
	lGrid = Grid.data();
	for (iXPt=xStart; iXPt<xEnd; iXPt++) {
		//From the global index, not accumulated: the value must not depend on where a thread slice starts
		XGridValue = Origin.x + iXPt * XGridInc;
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
				lGrid[n] = PointAmplitude(XGridValue, YGridValue, ZGridValue, atomList, Shells, reducedVector,
										  shellTypes, shellIndex, shellsPerAtom);
				lGridMax = std::max(lGridMax, lGrid[n]);
				lGridMin = std::min(lGridMin, lGrid[n]);
				n++;
				ZGridValue += ZGridInc;
			}
			YGridValue += YGridInc;
		}
	}
	lGridMax = std::max(lGridMax, fabs(lGridMin));
	return lGridMax;
}
