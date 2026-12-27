/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Frame.h

	class to organize all data specific to one particular geometry point

	BMB 4/1998
*/

#ifndef __Frame__
#define __Frame__

#include "MyTypes.h"
#include "Fragmentation.h"
#include "SpectrumData.h"
/* #include "MolDisplayWin.h" */

class MoleculeData;
class WinPrefs;
class Progress;
struct GaussHermiteData;
class BasisSet;
struct MolDenFunctions;
class GradientData;
class AtomTypeList;
class XMLElement;
#ifdef USE_OPENBABEL
class OBMol;
#endif

#if defined(WIN32)
#undef AddAtom
#endif

#include <memory>
#include <vector>
#include <map>

class Frame;
class Frame {
		friend class FileReader;
		friend class GoldenDump;
		friend class CoreAccess;
		friend class MoleculeData;
		friend class Surf2DBase;
		friend class Surf3DBase;
		friend class Orb2DSurface;
		friend class Orb3DSurface;
		friend class TEDensity3DSurface;
		friend class TEDensity2DSurface;
		friend class TEDensity1DSurface;
		friend class MOPacInternals;
		friend class DataGroup;
		friend class SceneBuilder;
		friend class SceneBuilderTestAccess;
	private:
		double		Energy;
		std::vector<EnergyValue> Energies;
		float		time;
		long		IRCPt;
		/// The atoms; the size is the atom count (GetNumAtoms), there is no separate counter.
		/// Indexing is unchecked, as before. A pointer or reference into it is invalidated by
		/// AddAtom (even for an append when the capacity is used up), so do not hold one across it.
		std::vector<mpAtom> Atoms;
		std::vector<Bond> Bonds;	///< The bonds; the size is the bond count (GetNumBonds). Same rules as Atoms.
		/// Offset of each special atom, indexed by atom number. Empty until the first special
		/// atom is stored; afterwards it is exactly as long as Atoms and kept in step by
		/// AddAtom and DeleteAtom (so an offset stays with its atom).
		std::vector<CPoint3D> SpecialAtoms;
		std::unique_ptr<VibRec> Vibs; ///< null when the frame has no normal modes
		/// Owned orbital sets, in the order they were added; no entry is null.
		std::vector<std::unique_ptr<OrbitalRec>> Orbs;
		/// Owned surfaces in display order (the order they were appended in).
		std::vector<std::unique_ptr<Surface>> Surfaces;
		std::unique_ptr<GradientData> Gradient;	///< null when the frame has no gradient data
		/// Excited states and NMR data of this geometry; empty when there are none.
		mmp::SpectrumData Spectra;
		/// The fragments of a fragmented calculation; empty when there are none.
		mmp::Fragmentation Fragments;

		long		natoms_selected;
		MoleculeOwner *MolWin;	///< May be NULL (no UI).
		long		targeted_atom;

		/// Insert a copy of atom at index (appended when index is outside 0..GetNumAtoms()-1)
		/// and return its address. Renumbers the bonds, the special atoms and the targeted
		/// atom of the atoms above it, and discards what was computed for the old atoms
		/// (normal modes, orbitals, surfaces, excited states and NMR data).
		mpAtom * InsertAtom(const mpAtom & atom, long index);

		/// For each atom, the valences its multiple bonds in bonds use up (see FollowBondOrders)
		std::vector<int> ExtraValences(const std::vector<Bond> & bonds) const;
		/// Adjust a p-block atom's coordination number, and so its open bonding sites, when the
		/// valences used by its multiple bonds change from before to after.
		void FollowBondOrders(long iatom, int before, int after);

	public:
		Frame(MoleculeOwner *MolWin);
		~Frame(void);
		Frame(const Frame &) = delete;
		Frame & operator=(const Frame &) = delete;

		Surface * GetSurface(long SurfaceNum);
		const Surface * GetSurface(long SurfaceNum) const;
		Surface * GetSurfaceWithID(long SurfaceID);
		const std::vector<std::unique_ptr<OrbitalRec>> & GetOrbitalSetVector(void) const {
			return Orbs;
		}
		/// The frame takes ownership of the set and returns it (non-owning, valid
		/// until the orbitals are deleted). A null set is ignored.
		OrbitalRec * AddOrbitalSet(std::unique_ptr<OrbitalRec> orbitals) {
			OrbitalRec * result = orbitals.get();
			if (result) Orbs.push_back(std::move(orbitals));
			return result;
		}
		void DeleteSurface(long SurfaceNum);
		void DeleteSurfaceWithID(long SurfaceID);
		/// The frame takes ownership of the surface and returns it (non-owning,
		/// valid until it is deleted or the frame is destroyed). A null surface is ignored.
		template <class SurfaceT>
		SurfaceT * AppendSurface(std::unique_ptr<SurfaceT> NewSurface) {
			SurfaceT * result = NewSurface.get();
			if (result) Surfaces.push_back(std::move(NewSurface));
			return result;
		}
		long GetNumSurfaces(void) const;
		/// Excited states and NMR data. Every change of the atom list (adding, deleting,
		/// reordering an atom or changing its element) discards them.
		const mmp::SpectrumData & GetSpectrumData(void) const { return Spectra; }
		/// False, leaving the frame as it was, when the per-atom lists do not have the
		/// sizes of this frame's atoms.
		bool SetSpectrumData(mmp::SpectrumData data);
		void DiscardSpectrumData(void) { Spectra = mmp::SpectrumData(); }
		/// The fragments read from a file. They follow the atoms as they are added,
		/// deleted and reordered. For GAMESS FMO ids use MoleculeData::GetFragmentation.
		const mmp::Fragmentation & GetFrameFragmentation(void) const { return Fragments; }
		/// False, leaving the frame as it was, when the indices do not fit this
		/// frame's atoms (see Fragmentation::FitsAtoms).
		bool SetFragmentation(mmp::Fragmentation fragmentation);
		/// Direct access to an atom or bond by index. The index is not checked (as before).
		/// The reference is invalidated by AddAtom/DeleteAtom (AddBond/DeleteBond for bonds).
		mpAtom & GetAtom(long index) {return Atoms[index];}
		const mpAtom & GetAtom(long index) const {return Atoms[index];}
		Bond & GetBond(long index) {return Bonds[index];}
		const Bond & GetBond(long index) const {return Bonds[index];}
		/// The atom or bond array (GetNumAtoms/GetNumBonds entries); same invalidation rules as GetAtom.
		mpAtom * GetAtomData(void) {return Atoms.data();}
		Bond * GetBondData(void) {return Bonds.data();}
		const mpAtom * GetAtomData(void) const {return Atoms.data();}
		const Bond * GetBondData(void) const {return Bonds.data();}
		/// Read-only views of the atom, bond and special atom offset lists (for undo snapshots).
		const std::vector<mpAtom> & GetAtoms(void) const {return Atoms;}
		const std::vector<Bond> & GetBonds(void) const {return Bonds;}
		const std::vector<CPoint3D> & GetSpecialAtomOffsets(void) const {return SpecialAtoms;}
		/// Replace the atoms, bonds and special atom offsets with a copy taken earlier from
		/// GetAtoms, GetBonds, GetSpecialAtomOffsets and GetFrameFragmentation (all from the same
		/// moment, the offsets empty or one per atom). Unlike DeleteAtom it does not touch selection or computed data,
		/// except that the spectrum data is discarded when the elements differ.
		void RestoreAtomsAndBonds(const std::vector<mpAtom> & atoms,
								  const std::vector<Bond> & bonds,
								  const std::vector<CPoint3D> & specialAtoms,
								  const mmp::Fragmentation & fragmentation);
		double GetEnergy(TypeOfEnergy t) const;
		inline double GetEnergy(void) const {return Energy;};
		void SetEnergy(const double & val, TypeOfEnergy t);
		double GetKineticEnergy(void) const;
		double GetMP2Energy(void) const;
		void SetMP2Energy(const double & val) { SetEnergy(val, TypeOfEnergy::PT2Energy); };
		inline float GetTime(void) const {return time;};
		inline void SetEnergy(const double & val) {Energy = val;};
		void SetKineticEnergy(const double & val) { SetEnergy(val, TypeOfEnergy::KineticEnergy); };
		inline void SetTime(const float & val) {time = val;};
		void ChangeBond(long TheBond, short WhichPart, long TheAtom);
		long GetBondAtom(long WhichBond, short ThePart);
		short GetAtomType(long theAtom) const;
		bool SetAtomType(long theAtom, short atmType);
		bool GetAtomPosition(long theAtom, CPoint3D & p) const;
		bool SetAtomPosition(long theAtom, const CPoint3D & p);
		mpAtom * AddAtom(int AtomType, const CPoint3D & AtomPosition, long index=-1);
		mpAtom *AddAtom(const mpAtom& atm, long index=-1, const CPoint3D *pos = NULL);
		//BondExists returns the id of the bond, -1 otherwise
		long BondExists(long atom1, long atom2) const;
		void DeleteAtom(long AtomNum);
		//AddBond validates the two atom references, but does not check the uniqueness of the bond
		//It leaves the atoms' coordination numbers alone (unlike SetBondOrder, DeleteBond, DeleteAtom,
		//ChangeBond and SetBonds): CML files and builder prototypes give their atoms' numbers themselves.
		bool AddBond(long Atom1, long Atom2, const BondOrder & b = BondOrder::kSingleBond);
		void DeleteBond(long BondNum);
			/**
			 * Autmatically determines bonds based in atomic radii and interatomic distances
			 * along with user selected tolerances.
			 * @param Prefs The user preferences object.
			 * @param KeepOldBonds If true bonds will only be added to the existing set.
			 * @param ProgressInd A progress window to indicate long operational status
			 * @param selectedOnly If true bonds for the currently selected set of atoms will be
			 *                     erased and redetermined.
			 */
		void SetBonds(WinPrefs * Prefs, bool KeepOldBonds, Progress * ProgressInd, bool selectedOnly=false);
		/// Store the offset of special atom AtomNum. False unless 0 <= AtomNum < GetNumAtoms(),
		/// so add the atom first.
		bool AddSpecialAtom(CPoint3D Vector, long AtomNum);
		bool SurfaceExportPossible(void);
		void ExportSurface(BufferFile * Buffer);
		AtomTypeList * GetAtomTypes(void);
		inline long GetNumBonds(void) const {return static_cast<long>(Bonds.size());};
		inline long GetNumAtoms(void) const {return static_cast<long>(Atoms.size());};
		inline Bond * GetBondLoc(long ibond) {return &(Bonds[ibond]);};
		float GetBondLength(long ibond);
		/**
		 * Set a bond's length by moving the atoms on one side of it (the side with fewer atoms)
		 * rigidly along the bond; in a ring, only one of its two atoms. A single, double or triple
		 * bond takes the order SetBonds would guess for the new length, if the preferences ask for
		 * that. No other bond changes. False, with nothing changed, for a bad bond index, a length
		 * that is not positive and finite, or atoms in the same place.
		 */
		bool SetBondLength(long ibond, float length, const WinPrefs & prefs);
		long GetNumMMAtoms(void);
		/** Toggle the visibility of MM atoms (ie in SiMOMM runs).
		 */
		void toggleMMAtomVisibility(void);
		/** Toggle the visibility of ab initio atoms.
		 */
		void toggleAbInitioVisibility(void);
		/** Toggle the visibility of effective fragments.
		 */
		void toggleEFPVisibility(void);
		bool GetBondLength(long atom1, long atom2, float * length);
		bool GetBondAngle(long atom1, long BondAtom, long AngleAtom, float * angle);
		bool GetBondDihedral(long atom1, long BondAtom, long AngleAtom, long DihedralAtom,
			float * angle);
		inline bool GetBondSelectState(long BondNum) const {return ((BondNum<GetNumBonds())?Bonds[BondNum].GetSelectState():false);};
		inline void SetBondSelectState(long BondNum, bool state)
			{if (BondNum<GetNumBonds()) Bonds[BondNum].SetSelectState(state);};
		inline BondOrder GetBondOrder(long BondNum) const {return Bonds[BondNum].Order;};
		long GetNumElectrons(void) const;
		/// Change a bond's order; the coordination numbers of its two atoms follow. No-op if out of range.
		void SetBondOrder(long BondNum, BondOrder NewOrder);
		void ParseGAMESSGuessVectors(BufferFile * Buffer, long NumFuncs, TypeOfWavefunction t, Progress * lProgress);
		void ParseGAMESSMCSCFVectors(BufferFile * Buffer, long NumFuncs, long NumOrbs, Progress * lProgress);
		/** Parse the GAMESS CAS-SCF Diabatic Molecular Orbitals
		 * @param Buffer the input buffer.
		 * @param NumFuncs the number of basis functions.
		 * @param NumOrbs the expected number of orbitals (will not parse more than this number).
		 * @param lProgress the progress indicator.
		 */
		void ParseGAMESSMCSCFDiabaticVectors(BufferFile * Buffer, long NumFuncs, long NumOrbs, Progress * lProgress);
		void ParseGAMESSCIVectors(BufferFile * Buffer, long NumFuncs, Progress * lProgress);
		/** Parse the GAMESS UHF natural orbitals and occupation numbers.
		 * @param Buffer the input buffer.
		 * @param NumFuncs the number of basis functions.
		 * @param lProgress the progress indicator.
		 */
		void ParseUHFNOs(BufferFile * Buffer, long NumFuncs, Progress * lProgress);
		/** Parse the GAMESS TD-DFT natural orbitals and occupation numbers.
		 * @param Buffer the input buffer.
		 * @param NumFuncs the number of basis functions.
		 * @param lProgress the progress indicator.
		 */
		void ParseTDDFTNOs(BufferFile * Buffer, long NumFuncs, Progress * lProgress);
		/** Parse the GAMESS EOM-CC natural orbitals and occupation numbers.
		 * @param Buffer the input buffer.
		 * @param NumFuncs the number of basis functions.
		 * @param lProgress the progress indicator.
		 */
		void ParseGAMESSEOM_CC_Vectors(BufferFile * Buffer, long NumFuncs, Progress * lProgress);
		/** Parse the GAMESS GVB Pair orbitals.
		 * @param Buffer the input buffer.
		 * @param NumFuncs the number of basis functions.
		 * @param NumGVBPairs the number of GVB orbital pairs.
		 * @param lProgress the progress indicator.
		 */
		void ParseGVBGIOrbitals(BufferFile * Buffer, const long & NumFuncs, const long & NumGVBPairs, Progress * lProgress);
		OrbitalRec * ParseGAMESSEigenVectors(BufferFile * Buffer, long NumFuncs, long NumOrbs,
			long NumBetaOrbs, const long & NumOccAlpha, const long & NumOccBeta, const TypeOfWavefunction & method, Progress * lProgress);
		OrbitalRec * ParseGAMESSLMOs(BufferFile * Buffer, long NumFuncs, long NumAlphaOrbs,
			long NumOccBeta, Progress * lProgress, bool OrientedSet);
		/// Reads the [MO] section, whose vectors are over the given functions, into an orbital set
		/// over the Cartesian functions of basis.
		void ReadMolDenOrbitals(BufferFile * Buffer, const BasisSet & basis,
								const MolDenFunctions & functions);
		void ReadMP2Vectors(BufferFile * Buffer, BufferFile * DatBuffer, long NumFuncs,
			Progress * lProgress, long * readflag);
		float CalculateMEP(float x, float y, float z, BasisSet * Basis,
			AODensity * TotalAODensity, GaussHermiteData * GHData, float * ElectronicMEP, float * NuclearMEP);
		AODensity * GetAODensity(BasisSet * basis, const long & targetOrbSet);
		void ReadGradient(BufferFile * Buffer, FileOffset SearchLength);
		float GetRMSGradient(void) const;
		float GetMaxGradient(void) const;
		/// True when the frame has gradient data of any kind (the RMS or maximum may still be unknown)
		bool HasGradientData(void) const {return Gradient != nullptr;}
		/// False when the file gave no value and none could be derived from vectors.
		bool HasRMSGradient(void) const;
		bool HasMaxGradient(void) const;
		void SetRMSGradient(float val);
		void SetMaximumGradient(float val);
		inline VibRec * GetFrequencies(void) const { return Vibs.get(); };
		/// Replaces the normal modes by a copy, whose vectors must be of as many atoms.
		void SetFrequencies(const VibRec & modes) { Vibs = std::make_unique<VibRec>(modes); }
		inline long GetNumberNormalModes(void) const {return ((Vibs!=NULL)?Vibs->GetNumModes():0);}
		void ParseNormalModes(BufferFile * Buffer, Progress *, WinPrefs *);
		/** Parse raman intensity information from TDHFX output */	
		void ParseTDHFXRaman(BufferFile * Buffer, Progress *);
		void ParseMolDenFrequencies(BufferFile * Buffer, WinPrefs *);
		void DeleteOrbitals(void);
		bool ReadCMLMolecule(XMLElement * molElement);
		bool ParseAtomXML(XMLElement * atomXML, std::map<std::string, long> & idList);
		void ParseAtomArray(XMLElement * arrayXML, std::map<std::string, long> & idList);
		bool ParseBondXML(XMLElement * bondXML, const std::map<std::string, long> & idList);
		void ParseBondArrayXML(XMLElement * arrayXML, const std::map<std::string, long> & idList);
		void ParseAtomAttributeArrayXML(XMLElement * atomXML, const std::map<std::string, long> & idList);
		long WriteCMLFrame(XMLElement * parent, bool AllData);

		void resetAllSelectState();
		bool SetAtomSelection(long atom_id, bool select_it);
		bool GetAtomSelection(long atom_id) const;
		long GetNumAtomsSelected(void) const;
		long GetAtomNumBonds(long atom_id) const;
#ifdef USE_OPENBABEL
		OBMol * ConvertToOBMol(void) const;
		bool ConvertFromOBMol(const OBMol & mol);
#endif
		bool SetAtomOxidationNumber(long atom_id, int ox_num);
		long GetAtomOxidationNumber(long atom_id);

		//
		inline long GetTargetAtom() const { return targeted_atom; }
		inline void SetTargetAtom(long id) { targeted_atom = id; }
		/// Test to see if the gradient vector is avalable for use for display
		bool GradientVectorAvailable(void) const;
		/* Retrive the gradient vector for theAtom, returns true if successful
		 * @param theAtom the atom to pull from the array
		 * @param GradientVector upon return contains the gradient vector for theAtom
		 */
		bool RetrieveAtomGradient(long theAtom, CPoint3D & gradVector) const;
};

#endif
