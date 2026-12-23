/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Gradient.h

	class to organize gradient data for a given geometry

	BMB 6/1998
*/

#ifndef __Gradient__
#define __Gradient__
#include <vector>
#ifndef __BFile__
#include "BFiles.h"
#endif
#ifndef __MyTypes__
#include "MyTypes.h"
#endif
class XMLElement;

class GradientData {
	private:
		float		RMS;		// valid only if HasRMS()
		float		Maximum;	// valid only if HasMaximum()
		bool		RMSKnown;
		bool		MaximumKnown;
		std::vector<CPoint3D>	CartesianGradient;	// one vector per atom, empty if not available
	public:
		GradientData(void);
		GradientData(const GradientData &) = delete;
		GradientData & operator=(const GradientData &) = delete;
		float GetRMS(void) const {return RMS;};
		float GetMaximum(void) const {return Maximum;};
		/* The summary values are either read from the file or derived from the
		 * vectors; a value that is neither is reported as unavailable, never as
		 * a number. GetRMS/GetMaximum return a placeholder (-1/0) in that case.
		 */
		bool HasRMS(void) const {return RMSKnown;};
		bool HasMaximum(void) const {return MaximumKnown;};
		void SetRMS(float v) {RMS = v; RMSKnown = true;};
		void SetMaximum(float v) {Maximum = v; MaximumKnown = true;};
		/* Fill in whichever of RMS and Maximum the file did not give, from the
		 * Cartesian vectors: RMS = sqrt(sum of squared components / (3 N)) and
		 * Maximum = largest absolute component (the GAMESS definitions).
		 * Does nothing without vectors.
		 */
		void DeriveSummaryFromVectors(void);
		/// Replace the vectors (hartree/bohr, one per atom) and derive RMS and maximum from them.
		void SetVectors(std::vector<CPoint3D> vectors);
		/// Turn the vectors with the molecule (the rotation part of transform only: they
		/// are directions). RMS and Maximum stay as read or derived for the calculation.
		void Rotate(const Matrix4D transform);
		bool ParseGAMESSGradient(BufferFile * Buffer, long NumAtoms, FileOffset SearchLength,
			int Style);
		/* Retrive the gradient vector for theAtom, returns true if successful
		 * @param theAtom the atom to pull from the array
		 * @param GradientVector upon return contains the gradient vector for theAtom
		 */
		bool RetrieveAtomGradient(long theAtom, CPoint3D & GradientVector) const;
		/* Test to see if the gradient vector is available for display.
		 * @param NumAtoms the number of atoms for the coordinates to confirm the gradient vector is the same length
		 */
		bool GradientVectorAvailable(long NumAtoms) const {return (!CartesianGradient.empty() && (static_cast<long>(CartesianGradient.size())==NumAtoms));};
		void WriteXML(XMLElement * parent);
		void ReadXML(XMLElement * gradXML);
};

#endif
