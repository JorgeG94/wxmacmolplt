/*
 *  (c) 2005 Iowa State University
 *      see the LICENSE file in the top level directory
 */
/* CML name tables and conversion functions (split out of CML.cpp) */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BFiles.h"
#include "myFiles.h"
#include "Progress.h"
#include "Prefs.h"
#include "Gradient.h"
#include "BasisSet.h"
#include "GlobalExceptions.h"
#include <iomanip>
#include <limits>

#include <string>
#include <sstream>
#include <string.h>
#include <iomanip>
#include <stdio.h>

#include "XML.hpp"
#include "CML.h"
#include "Internals.h"
#include "InputData.h"
#include "Math3D.h"
#if defined(WIN32)
#undef AddAtom
#endif

#pragma mark -
#pragma mark CML_Element
const char * CML_convert(CML_Element t)
{       
    switch(t)
    {   
        case CMLElement:
            return "cml";
        case MoleculeElement:
            return "molecule";
        case AtomArrayElement:
            return "atomArray";
        case AtomElement:
            return "atom";
		case BondArrayElement:
            return "bondArray";
        case BondElement:
            return "bond";
        case StringArrayElement:
            return "stringArray";
		case FloatArrayElement:
            return "floatArray";
        case IntegerArrayElement:
            return "integerArray";
		case ScalarElement:
			return "scalar";
		case MatrixElement:
			return "matrix";
		case MetaDataElement:
			return "metadata";
		case MetaDataListElement:
			return "metadataList";
        case ArrayElement:
            return "array";
		case ListElement:
			return "list";
		default:
            return "invalid";
    }
}
#pragma mark CML_Attribute
const char * CML_convert(CML_Attribute t) {

    switch(t)
    {   
        case IdAttr:
            return "id";
        case atomIdAttr:
            return "atomID";
        case titleAttr:
            return "title";
        case elementTypeAttr:
            return "elementType";
        case X3Attr:
            return "x3";
        case Y3Attr:
            return "y3";
        case Z3Attr:
            return "z3";
        case xyz3Attr:
            return "xyz3";
        case orderAttr:
            return "order";
        case atomRefs2Attr:
            return "atomRefs2";
        case bondRefsAttr:
            return "bondRefs";
        case atomRef1Attr:
            return "atomRef1";
        case atomRef2Attr:
            return "atomRef2";
        case atomRefAttr:
            return "atomRef";
        case builtinAttr:
            return "builtin";
        case dataTypeAttr:
            return "dataType";
        case rowsAttr:
            return "rows";
        case columnsAttr:
            return "columns";
        case sizeAttr:
            return "size";
		case nameAttr:
			return "name";
		case contentAttr:
			return "content";
		case selectedAttr:
			return "selected";
		case invisibleAttr:
			return "invisible";
		case symmetryUniqueAttr:
			return "symmetryUnique";
		case effectiveFragmentIdAttr:
			return "effectiveFragmentId";
		case SIMOMMFlagAttr:
			return "IsSIMOMMAtom";
		case coordinationNumberAttr:
			return "coordinationNumber";
		case lonePairCountAttr:
			return "lonePairCount";
        default:
            return "invalid";
    }
}  
const char * CML_convert(BondOrder t)
{       
    switch(t)
    {   //CML only maps to the three basic bond types
        case kHydrogenBond:
            return "H";
        case kSingleBond:
            return "S";
        case kDoubleBond:
            return "D";
        case kTripleBond:
            return "T";
        case kAromaticBond:
            return "A";
        case kMixedBonds:
            return "M";
		default:
            return "invalid";
    }
}
#pragma mark MMP_NameSpace
const char * CML_convert(MMP_NameSpace t)
{       
    switch(t)
    {   //Extra MacMolPlt specific XML elements...
        case MMP_RotationMatrix:
            return "Rotation Matrix";
		case MMP_Energy:
			return "Energy";
		case MMP_KineticEnergy:
			return "Kinetic Energy";
		case MMP_MP2Energy:
			return "MP2 Energy";
		case MMP_Time:
			return "Time";
		case MMP_ReactionCoord:
			return "Reaction Coordinate";
		case MMP_RMSGradient:
			return "RMS Gradient";
		case MMP_MaxGradient:
			return "Maximum Gradient";
		case MMP_CartesianGradient:
			return "Cartesian Gradient";
		default:
            return "invalid";
    }
}
#pragma mark MMP_VibRecNameSpace
const char * CML_convert(MMP_VibRecNameSpace t)
{       
    switch(t)
    {   //Extra MacMolPlt specific XML elements...
		case MMP_CurrentMode:
			return "Current Mode";
		case MMP_VibIntensity:
			return "Intensity";
		case MMP_VibFrequencies:
			return "Frequencies";
		case MMP_NormalModesCount:
			return "NumberModes";
		case MMP_VibNormalModes:
			return "Normal Modes";
		case MMP_Symmetry:
			return "Symmetry";
		case MMP_ReducedMass:
			return "Reduced Mass";
		case MMP_RamanIntensity:
			return "Raman Intensity";
		case MMP_Depolarization:
			return "Depolarization";
		default:
            return "invalid";
    }
}
#pragma mark MMP_MetadataNamespace
const char * CML_convert(MMP_MetadataNamespace t)
{       
    switch(t)
    {   //Extra MacMolPlt specific XML elements...
        case MMP_MaxSize:
            return "Maximum Size";
        case MMP_WindowSize:
            return "Window Size";
		case MMP_CurrentFrame:
			return "Current Frame";
		case MMP_DrawNormalMode:
			return "Draw Normal Mode";
		case MMP_DrawSpecialAtoms:
			return "Draw Special Atoms";
		case MMP_ShowAxis:
			return "Show Axis";
		case MMP_ShowAtomLabels:
			return "Show Atom Labels";
		case MMP_LabelHAtoms:
			return "Label Hydrogen Atoms";
		case MMP_ShowAtomNumbers:
			return "Show Atom Numbers";
		case MMP_InternalCoordinates:
			return "InternalCoordinates";
		case MMP_BasisSet:
			return "BasisSet";
		case MMP_FragmentNameList:
			return "FRAGNAMEList";
		case MMP_FragmentDefinitions:
			return "FragmentDefinitions";
		case MMP_InputOptions:
			return "InputOptions";
		case MMP_Annotations:
			return "Annotations";
		case MMP_Structures:
			return "Structures";
		case MMP_Preferences:
			return "Preferences";
		case MMP_WindowData:
			return "WindowInformation";
		case MMP_Use3DMode:
			return "Use3DDrawing";
		default:
            return "invalid";
    }
}
#pragma mark MMP_MolListNameSpace
const char * CML_convert(MMP_MolListNameSpace t)
{       
    switch(t)
    {   //Items for inside the List item in Molecule elements
		case MMP_ScalarElement:
			return "scalar";
		case MMP_BondArrayElement:
            return "bondArray";
		case MMP_Gradient:
			return "Gradient";
		case MMP_NormalModes:
			return "NormalModes";
        case MMP_OrbitalSet:
            return "OrbitalSet";
        case MMP_SurfaceDescription:
            return "Surface";
        case MMP_AtomAttrArrayElement:
            return "atomArray";
		default:
            return "invalid";
    }
}
#pragma mark MMP_SurfaceNameSpace
const char * CML_convert(MMP_SurfaceNameSpace t)
{       
    switch(t)
    {   //Items for inside the List item in Molecule elements
		case MMP_BaseSurface:
			return "SurfaceCore";
        case MMP_OrbSurfBase:
            return "OrbitalSurfaceBase";
        case MMP_1DSurface:
            return "Surface1D";
        case MMP_2DSurface:
            return "Surface2D";
        case MMP_3DSurface:
            return "Surface3D";
        case MMP_VisibleAttr:
            return "visible";
        case MMP_SurfaceId:
            return "SurfaceId";
        case MMP_SurfaceLabel:
            return "Label";
        case MMP_OrbSurfPlotOrb:
            return "SelectedOrbital";
        case MMP_OrbSurfTargetSet:
            return "SelectedOrbitalSet";
        case MMP_OrbSurfUseAOs:
            return "SelectAOs";
        case MMP_OrbSurfUseBetaOrbs:
            return "SelectBetaOrbitals";
        case MMP_OrbSurfPhaseChage:
            return "InvertPhase";
        case MMP_OrbSurfSpherical:
            return "UseSphericalHarmonics";
        case MMP_OrbSurfOccNums:
            return "ShowOccupationNumbers";
        case MMP_SurfOrigin:
            return "SurfaceOrigin";
        case MMP_SurfXInc:
            return "SurfaceXIncrement";
        case MMP_SurfYInc:
            return "SurfaceYIncrement";
        case MMP_SurfZInc:
            return "SurfaceZIncrement";
        case MMP_SurfGridMax:
            return "MaxGridValue";
		case MMP_SurfGridMin:
			return "MinGridValue";
        case MMP_SurfNumGridPoints:
            return "NumberGridPoints";
        case MMP_SurfPosColor:
            return "PositiveColor";
        case MMP_SurfNegColor:
            return "NegativeColor";
        case MMP_SurfTransColor:
            return "TransparentColor";
        case MMP_SurfNumContours:
            return "NumberContours";
        case MMP_SurfMaxContourValue:
            return "MaximumContourValue";
        case MMP_SurfShowZeroContour:
            return "ShowZeroContour";
        case MMP_SurfScreenPlane:
            return "UseScreenPlane";
        case MMP_SurfDashedContours:
            return "UseDashedContours";
        case MMP_SurfPosNegContours:
            return "ShowPositiveNegativeContours";
		case MMP_DisplayPlane:
			return "DisplayPlane";
        case MMP_SurfMaxMEPValue:
            return "MaximumSurfaceValue";
        case MMP_SurfGrid:
            return "GridValues";
        case MMP_SurfNumXGridPoints:
            return "NumberXGridPoints";
        case MMP_SurfNumYGridPoints:
            return "NumberYGridPoints";
        case MMP_SurfNumZGridPoints:
            return "NumberZGridPoints";
        case MMP_SurfContourValue:
            return "ContourValue";
        case MMP_SurfGridSize:
            return "GridSize";
        case MMP_SurfSolidSurface:
            return "SolidSurface";
        case MMP_SurfColorizeSurface:
            return "ColorizeSurfaceByValue";
        case MMP_SurfUseSurfaceNormals:
            return "UseNormals";
        case MMP_SurfUseRGBColor:
            return "UseRGBColorization";
        case MMP_SurfInvertRGBColor:
            return "InvertRGBColorization";
        case MMP_SurfFixedGrid:
            return "FixedGrid";
        case MMP_SurfContourPosNeg:
            return "ContourPositiveNegative";
        case MMP_SurfNumVertices:
            return "NumberVertices";
        case MMP_SurfNumPosTris:
            return "NumberPositiveTriangles";
        case MMP_SurfNumNegTris:
            return "NumberNegativeTriangles";
        case MMP_SurfVertices:
            return "Vertices";
        case MMP_SurfVerticesList:
            return "TriangleList";
        case MMP_SurfNormals:
            return "Normals";
        case MMP_SurfSurfaceValues:
            return "SurfaceValues";
        case MMP_SurfEndpoint1:
            return "Endpoint1";
        case MMP_SurfEndpoint2:
            return "Endpoint2";
		default:
            return "invalid";
    }
}
#pragma mark MMP_OrbitalSetNS
const char * CML_convert(MMP_OrbitalSetNS t)
{       
    switch(t)
    {   //Items for inside the List item in Molecule elements
        case MMP_OrbitalTypeAttr:
            return "Type";
		case MMP_WavefunctionType:
			return "wavefunction";
        case MMP_OrbitalLabel:
            return "Label";
        case MMP_NumAlphaOrbs:
            return "NumberAlpha";
        case MMP_NumBetaOrbs:
            return "NumberBeta";
        case MMP_NumOccAlphaOrbs:
            return "AlphaOccupied";
        case MMP_NumOccBetaOrbs:
            return "BetaOccupied";
        case MMP_NumBasisFunctions:
            return "NumberBasisFunctions";
		case MMP_StartingOrbOffset:
			return "StartingOrbitalOffset";
		case MMP_OrbVectors:
			return "Vectors";
		case MMP_BetaOrbVectors:
			return "BetaVectors";
		case MMP_OrbEnergies:
			return "Energies";
		case MMP_BetaOrbEnergies:
			return "BetaEnergies";
		case MMP_OrbOccupations:
			return "Occupations";
		case MMP_BetaOrbOccupations:
			return "BetaOccupations";
		case MMP_OrbSyms:
			return "Symmetries";
		case MMP_BetaOrbSyms:
			return "BetaSymmetries";
		default:
            return "invalid";
    }
}
#pragma mark MMP_MetaWindowItems
const char * CML_convert(MMP_MetaWindowItems t)
{       
    switch(t)
    {   //Items for inside the List item in Molecule elements
        case MMP_MainWinRect:
            return "MainWindowRectangle";
		case MMP_CoordWinRect:
			return "CoordinateWindowRectangle";
        case MMP_BondsWinRect:
            return "BondsWindowRectangle";
		case MMP_EPlotWinRect:
			return "EnergyWindowRectangle";
		case MMP_FreqWinRect:
			return "FrequencyWindowRectangle";
		case MMP_SurfaceWinRect:
			return "SurfaceWindowRectangle";
		case MMP_PrefsWinRect:
			return "PreferencesWindowRectangle";
		default:
            return "invalid";
    }
}
#pragma mark MMP_InternalCoordNS
const char * CML_convert(MMP_InternalCoordNS t)
{       
    switch(t)
    {   //Items for inside the List item in Molecule elements
        case MMP_MOPacStyleInternals:
            return "MOPacInternalCoordinates";
		case MMP_MOPacStyleCount:
			return "count";
        case MMP_MOPacStyleConnections:
            return "ConnectionList";
		case MMP_MOPacStyleValues:
			return "Values";
		case MMP_MOPacStyleTypes:
			return "Types";
		default:
            return "invalid";
    }
}
#pragma mark MMP_BasisSetNS
const char * CML_convert(MMP_BasisSetNS t)
{       
    switch(t)
    {   //Items for inside the List item in Molecule elements
        case MMP_BasisSetElement:
            return "BasisSet";
		case MMP_BSMapLength:
			return "MapLength";
        case MMP_BSNumShells:
            return "NumberBasisShells";
		case MMP_BSNumFunctions:
			return "NumberBasisFunctions";
		case MMP_BasisShell:
			return "BasisShell";
		case MMP_BSMap:
			return "Map";
		case MMP_BSNucCharge:
			return "NuclearCharge";
		case MMP_BSShellType:
			return "ShellType";
		case MMP_BSNumPrims:
			return "NumberPrimitives";
		case MMP_BSExponent:
			return "Exponent";
		case MMP_BSNormCoef:
			return "NormalizedCoefficient";
		case MMP_BSInputCoef:
			return "InputCoefficient";
		default:
            return "invalid";
    }
}
#pragma mark MMP_InputOptionsNS
const char * CML_convert(MMP_InputOptionsNS t)
{       
    switch(t) {
        case MMP_InputOptionsElement:
            return "InputOptions";
		case MMP_IOControlGroupElement:
			return "ControlGroup";
        case MMP_IOSystemGroupElement:
            return "SystemGroup";
		case MMP_IOBasisGroupElement:
			return "BasisGroup";
		case MMP_IODataGroupElement:
			return "DataGroup";
		case MMP_IOGuessGroupElement:
			return "GuessGroup";
		case MMP_IOSCFGroupElement:
			return "SCFGroup";
		case MMP_IOMP2GroupElement:
			return "MP2Group";
		case MMP_IOHessianGroupElement:
			return "HessianGroup";
		case MMP_IOStatPtGroupElement:
			return "StatPtGroup";
		case MMP_IODFTGroupElement:
			return "DFTGroup";
		case MMP_IOEFPGroupElement:
			return "EFRAGGroup";
		case MMP_IOFMOGroupElement:
			return "FMOGroup";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOControlGroupNS
const char * CML_convert(MMP_IOControlGroupNS t)
{       
    switch(t) {
        case MMP_IOCGSCFType:
            return "SCFType";
		case MMP_IOCGRunType:
			return "RunType";
        case MMP_IOCGExeType:
            return "ExeType";
		case MMP_IOCGMPLevel:
			return "MPLevel";
		case MMP_IOCGCIType:
			return "CIType";
		case MMP_IOCGCCType:
			return "CCType";
		case MMP_IOCGMaxIterations:
			return "MaxIterations";
		case MMP_IOCGCharge:
			return "Charge";
		case MMP_IOCGMultiplicity:
			return "Multiplicity";
		case MMP_IOCGLocalization:
			return "Localization";
		case MMP_IOCGFriend:
			return "Friend";
		case MMP_IOCGPrintOption:
			return "PrintOption";
		case MMP_IOCGTolerance:
			return "IntegralTolerance";
		case MMP_IOCGCutoff:
			return "IntegralCutoff";
		case MMP_IOCGMolPlt:
			return "MolPlt";
		case MMP_IOCGPlotOrb:
			return "PlotOrb";
		case MMP_IOCGAIMPac:
			return "AIMPac";
		case MMP_IOCGRPac:
			return "RPac";
		case MMP_IOCGDFTActive:
			return "DFTActive";
		case MMP_IOCGSphericalHarm:
			return "SphericalHarmonics";
		case MMP_IOCGNormF:
			return "NormalizeF";
		case MMP_IOCGNormP:
			return "NormalizeP";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOSystemGroupNS
const char * CML_convert(MMP_IOSystemGroupNS t)
{       
    switch(t) {
        case MMP_IOSGTimeLimit:
            return "TimeLimit";
		case MMP_IOSGMemory:
			return "Memory";
        case MMP_IOSGTimeUnits:
            return "TimeUnit";
		case MMP_IOSGMemoryUnits:
			return "MemoryUnit";
		case MMP_IOSGKDiag:
			return "KDiag";
		case MMP_IOSGCoreFlag:
			return "Core";
		case MMP_IOSGBalanceType:
			return "LoadBalance";
		case MMP_IOSGXDR:
			return "XDR";
		case MMP_IOSGMemDDI:
			return "DDIMemory";
		case MMP_IOSGParallel:
			return "Parallel";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOBasisGroupNS
const char * CML_convert(MMP_IOBasisGroupNS t)
{       
    switch(t) {
        case MMP_IOBGBasisSet:
            return "BasisSet";
		case MMP_IOBGNumGauss:
			return "NumGauss";
        case MMP_IOBGNumDFuncs:
            return "NumDFunctions";
		case MMP_IOBGNumFFuncs:
			return "NumFFunctions";
		case MMP_IOBGNumPFuncs:
			return "NumPFunctions";
		case MMP_IOBGPolar:
			return "Polarization";
		case MMP_IOBGECPPotential:
			return "ECPotential";
		case MMP_IOBGDiffuseSP:
			return "DiffuseSP";
		case MMP_IOBGDiffuseS:
			return "DiffuseS";
		case MMP_IOBGDisableBS:
			return "ExternalBasis";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IODataGroupNS
const char * CML_convert(MMP_IODataGroupNS t)
{       
    switch(t) {
        case MMP_IODGTitle:
            return "Title";
		case MMP_IODGCoordType:
			return "CoordType";
        case MMP_IODGNumZVars:
            return "NumZVars";
		case MMP_IODGPointGroup:
			return "PointGroup";
		case MMP_IODGPointGroupOrder:
			return "PointGroupOrder";
		case MMP_IODGUnits:
			return "Units";
		case MMP_IODGNoSymFlag:
			return "NoSym";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOGuessGroupNS
const char * CML_convert(MMP_IOGuessGroupNS t)
{       
    switch(t) {
        case MMP_IOGGGuessType:
            return "GuessType";
		case MMP_IOGGNumOrbs:
			return "OrbitalCount";
        case MMP_IOGGPrintMO:
            return "PrintInitialMOs";
		case MMP_IOGGVecSource:
			return "VectorSource";
		case MMP_IOGGOrbReorder:
			return "ReorderOrbitals";
		case MMP_IOGGOrbMix:
			return "MixOrbitals";
		case MMP_IOGGMOTolZ:
			return "MOTolZ";
		case MMP_IOGGMOTolEquil:
			return "MOTolEquil";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOSCFGroupNS
const char * CML_convert(MMP_IOSCFGroupNS t)
{       
    switch(t) {
        case MMP_IOSGDirectSCF:
            return "DirectSCF";
		case MMP_IOSGFockDiff:
			return "FockDiff";
        case MMP_IOSGUHFNauralOrbitals:
            return "UHFNaturalOrbitals";
		case MMP_IOSGConvCriteria:
			return "ConverganceCriteria";
		case MMP_IOSGExtrap:
			return "Extrap";
		case MMP_IOSGDamp:
			return "Damp";
		case MMP_IOSGShift:
			return "Shift";
		case MMP_IOSGRestriction:
			return "Restrict";
		case MMP_IOSGDIIS:
			return "DIIS";
		case MMP_IOSGSOSCF:
			return "SOSCF";
		case MMP_IOSGDEM:
			return "DEM";
		case MMP_IOSGGVBNumCoreOrbs:
			return "GVBCoreObitalCount";
		case MMP_IOSGGVBNumPairs:
			return "GVBPairCount";
		case MMP_IOSGGVBNumOpenShells:
			return "GVBOpenShellCount";
		case MMP_IOSGGVBOpenShellDeg:
			return "GVBOpenShellDegeneracy";
		case MMP_IOSCFArrayElement:
			return "array";
		case MMP_IOSCFNPREOArrayElement:
			return "NPREOArray";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOMP2GroupNS
const char * CML_convert(MMP_IOMP2GroupNS t)
{       
    switch(t) {
        case MMP_IOMGCutOff:
            return "IntegralCutOff";
		case MMP_IOMGNumCoreElectrons:
			return "NumCoreElectrons";
        case MMP_IOMGMemory:
            return "Memory";
		case MMP_IOMGTransMethod:
			return "TransformationMethod";
		case MMP_IOMGAOInts:
			return "AOIntStorage";
		case MMP_IOMGLMOMP2:
			return "UseLocalizedOrbitals";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOHessGroupNS
const char * CML_convert(MMP_IOHessGroupNS t)
{       
    switch(t) {
        case MMP_IOHGDisplacementSize:
            return "DisplacementSize";
		case MMP_IOHGFrequencyScaleFactor:
			return "FrequencyScaleFactor";
        case MMP_IOHGMethod:
            return "Method";
		case MMP_IOHGDoubleDiff:
			return "DoubleDifference";
		case MMP_IOHGPurify:
			return "Purify";
		case MMP_IOHGInternalFC:
			return "PrintInternalFC";
		case MMP_IOHGVibAnalysis:
			return "VibrationalAnalysis";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IODFTGroupNS
const char * CML_convert(MMP_IODFTGroupNS t)
{       
    switch(t) {
        case MMP_IODFTGGridSwitch:
            return "GridSwitch";
		case MMP_IODFTThreshold:
			return "Threshold";
        case MMP_IODFTFunctional:
            return "Functional";
		case MMP_IODFTNumRadialGrids:
			return "NumRadialGrids";
		case MMP_IODFTNumThetaGrids:
			return "NumThetaGrids";
		case MMP_IODFTNumPhiGrids:
			return "NumPhiGrids";
		case MMP_IODFTNumRadialGridsInit:
			return "NumRadialGridsInit";
		case MMP_IODFTNumThetaGridsInit:
			return "NumThetaGridsInit";
		case MMP_IODFTNumPhiGridsInit:
			return "NumPhiGridsInit";
		case MMP_IODFTGridMethod:
			return "GridBased";
		case MMP_IODFTGetAuxFunctions:
			return "GetAuxFunctions";
		case MMP_IODFTThree:
			return "Three";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOStatPtGroupNS
const char * CML_convert(MMP_IOStatPtGroupNS t)
{       
    switch(t) {
        case MMP_IOSPGOptConvergance:
            return "ConverganceCriteria";
		case MMP_IOSPGInitTrustRadius:
			return "InitialTrustRadius";
        case MMP_IOSPGMaxTrustRadius:
            return "MaxTrustRadius";
		case MMP_IOSPGMinTrustRadius:
			return "MinTrustRadius";
		case MMP_IOSPGStatJumpSize:
			return "JumpSize";
		case MMP_IOSPGModeFollow:
			return "ModeToFollow";
		case MMP_IOSPGRadiusUpdate:
			return "RadiusUpdate";
		case MMP_IOSPGStatPoint:
			return "StationaryPoint";
		case MMP_IOSPGHessMethod:
			return "HessianMethod";
		case MMP_IOSPGMethod:
			return "Method";
		case MMP_IOSPGMaxSteps:
			return "MaximumSteps";
		case MMP_IOSPGnRecalcHess:
			return "RecalcHessianSteps";
		case MMP_IOSPGAlwaysPrintOrbs:
			return "AlwaysPrintOrbitals";
		case MMP_IOSPGHessEnd:
			return "HessianAtEnd";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOEFPGroupNS
const char * CML_convert(MMP_IOEFPGroupNS t)
{       
    switch(t) {
        case MMP_IOEFPCoordType:
            return "CoordType";
		case MMP_IOEFPPolMethod:
			return "PolMethod";
        case MMP_IOEFPPosition:
            return "Position";
		case MMP_IOEFPMaxBasisFuncs:
			return "MaxBasisFuncs";
		case MMP_IOEFPMaxMOs:
			return "MaxMOs";
		case MMP_IOEFPNumBufferMOs:
			return "NumBufferMOs";
		default:
            return "invalid";
    }
}
#pragma mark MMP_IOFMOGroupNS
const char * CML_convert(MMP_IOFMOGroupNS t)
{       
    switch(t) {
        case MMP_IOFMOActiveFlag:
            return "FMOActive";
		case MMP_IOFMONumFragments:
			return "NumberFMOFragments";
		case MMP_IOFMONBODY:
			return "NBody";
		case MMP_IOFMOOutputStyleFlag:
			return "INDATStyle";
		case MMP_IOFMOFramentArray:
			return "FragmentIdArray";
		case MMP_IOFMOFragmentNames:
			return "FragmentNames";
		case MMP_IOFMOFragmentCharges:
			return "FragmentCharges";
		case MMP_IOFMOFragmentMultArray:
			return "FragmentMultiplicities";
		case MMP_IOFMOFragmentSCFArray:
			return "FragmentSCF";
		case MMP_IOFMOLayerCount:
			return "LayerCount";
		case MMP_IOFMOMPArray:
			return "LayerMPn";
		case MMP_IOFMODFTArray:
			return "LayerDFT";
		case MMP_IOFMOSCFArray:
			return "LayerSCF";
		case MMP_IOFMOCCArray:
			return "LayerCC";
		case MMP_IOFMOTDArray:
			return "LayerTDDFT";
		default:
            return "invalid";
    }
}
#pragma mark MMP_WindowDataNS
const char * CML_convert(MMP_WindowDataNS t)
{       
    switch(t) {
        case MMP_WinDataMolWin:
            return "MoleculeDisplayWindow";
		case MMP_WinDataBondsWin:
			return "BondsWindow";
        case MMP_WinDataCoordsWin:
            return "CoordinatesWindow";
		case MMP_WinDataEnergyWin:
			return "EnergyPlotWindow";
		case MMP_WinDataFreqWin:
			return "FrequencyWindow";
		case MMP_WinDataSurfacesWin:
			return "SurfacesWindow";
		case MMP_WinDataInputBWin:
			return "InputBuilderWindow";
		case MMP_WinDataPrefWin:
			return "PreferencesWindow";
		case MMP_WinDataZMatWin:
			return "ZMatrixWindow";
		default:
            return "invalid";
    }
}
#pragma mark MMP_AnnotationTypesNS
const char * CML_convert(MMP_AnnotationTypesNS t)
{       
    switch(t) {
        case MMP_AnnotationMarker:
            return "Marker";
        case MMP_AnnotationLength:
            return "Length";
		case MMP_AnnotationAngle:
			return "Angle";
        case MMP_AnnotationDihedral:
            return "Dihedral";
		default:
            return "invalid";
    }
}
const char * SurfaceTypeToText(const SurfaceType & s)
{       
    switch(s)
    {   //Items for inside the List item in Molecule elements
		case kOrb3DType:
			return "Orbital3D";
        case kOrb2DType:
            return "Orbital2D";
        case kTotalDensity3D:
            return "TotalElectronDensity3D";
        case kTotalDensity2D:
            return "TotalElectronDensity2D";
		case kMEP2D:
			return "MolecularElectrostaticPotential2D";
		case kMEP3D:
			return "MolecularElectrostaticPotential3D";
		case kSolventType3D:
			return "Solvent3D";
		case kGeneral2DSurface:
			return "General2D";
		case kGeneral3DSurface:
			return "General3D";
        case kOrb1DType:
            return "Orbital1D";
        case kTotalDensity1D:
            return "TotalElectronDensity1D";
		case kMEP1D:
			return "MolecularElectrostaticPotential1D";
		case kGeneral1D:
			return "General1D";
		default:
            return "invalid";
    }
}  

#define MATCH(s, t, j, k, type)                                            \
if (!s || !*s) return false;                                             \
for (int i = (int) j; i != (int) k; ++i)                                 \
{                                                                        \
    if (strcmp(s, CML_convert((type) i)) == 0)                             \
    {                                                                      \
		t = (type) i;                                                        \
			return true;                                                     \
    }                                                                      \
}                                                                        \
return false;                                                            \

bool CML_convert(const char * s, CML_Element & t)
{
    MATCH(s, t, 0, NumberCMLElements, CML_Element)
}
bool CML_convert(const char * s, CML_Attribute & t)
{
    MATCH(s, t, 0, NumberCMLAttributes, CML_Attribute)
}
bool CML_convert(const char * s, MMP_NameSpace & t)
{
    MATCH(s, t, 0, NumberMMPNames, MMP_NameSpace)
}
bool CML_convert(const char * s, MMP_VibRecNameSpace & t)
{
    MATCH(s, t, 0, NumberMMPVibRecItems, MMP_VibRecNameSpace)
}
bool CML_convert(const char * s, MMP_MetadataNamespace & t)
{
    MATCH(s, t, 0, NumberMMPMetadataNames, MMP_MetadataNamespace)
}
bool CML_convert(const char * s, MMP_MolListNameSpace & t)
{
    MATCH(s, t, 0, NumberMMPMolListItems, MMP_MolListNameSpace)
}
bool CML_convert(const char * s, MMP_SurfaceNameSpace & t)
{
    MATCH(s, t, 0, NumberMMPSurfaceItems, MMP_SurfaceNameSpace)
}
bool CML_convert(const char * s, MMP_OrbitalSetNS & t)
{
    MATCH(s, t, 0, NumberMMPOrbitalSetNSItems, MMP_OrbitalSetNS)
}
bool CML_convert(const char * s, MMP_MetaWindowItems & t)
{
    MATCH(s, t, 0, NumberMMPMetaWindowItems, MMP_MetaWindowItems)
}
bool CML_convert(const char * s, MMP_InternalCoordNS & t)
{
    MATCH(s, t, 0, NumberMMPInternalCoordItems, MMP_InternalCoordNS)
}
bool CML_convert(const char * s, MMP_BasisSetNS & t)
{
    MATCH(s, t, 0, NumberMMPBasisSetItems, MMP_BasisSetNS)
}
bool CML_convert(const char * s, MMP_InputOptionsNS & t)
{
    MATCH(s, t, 0, NumberMMPInputOptions, MMP_InputOptionsNS)
}
bool CML_convert(const char * s, MMP_IOControlGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOControlGroupItems, MMP_IOControlGroupNS)
}
bool CML_convert(const char * s, MMP_IOSystemGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOSystemGroupItems, MMP_IOSystemGroupNS)
}
bool CML_convert(const char * s, MMP_IOBasisGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOBasisGroupItems, MMP_IOBasisGroupNS)
}
bool CML_convert(const char * s, MMP_IODataGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIODataGroupItems, MMP_IODataGroupNS)
}
bool CML_convert(const char * s, MMP_IOGuessGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOGuessGroupItems, MMP_IOGuessGroupNS)
}
bool CML_convert(const char * s, MMP_IOSCFGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOSCFGroupItems, MMP_IOSCFGroupNS)
}
bool CML_convert(const char * s, MMP_IOMP2GroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOMP2GroupItems, MMP_IOMP2GroupNS)
}
bool CML_convert(const char * s, MMP_IOHessGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOHessGroupItems, MMP_IOHessGroupNS)
}
bool CML_convert(const char * s, MMP_IODFTGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIODFTGroupItems, MMP_IODFTGroupNS)
}
bool CML_convert(const char * s, MMP_IOStatPtGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOStatPtGroupItems, MMP_IOStatPtGroupNS)
}
bool CML_convert(const char * s, MMP_IOEFPGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOEFPGroupItems, MMP_IOEFPGroupNS)
}
bool CML_convert(const char * s, MMP_IOFMOGroupNS & t)
{
    MATCH(s, t, 0, NumberMMPIOFMOGroupItems, MMP_IOFMOGroupNS)
}
bool CML_convert(const char * s, MMP_WindowDataNS & t)
{
    MATCH(s, t, 0, NumberMMPWindowDataItems, MMP_WindowDataNS)
}
bool CML_convert(const char * s, MMP_AnnotationTypesNS & t)
{
    MATCH(s, t, 0, NumberMMPAnnotationTypes, MMP_AnnotationTypesNS)
}
bool TextToSurfaceType(const char * t, SurfaceType & s) {
	if (!t || !*t) return false;
	for (int i = 0; i != NumSurfaceTypes; ++i)
	{
		if (strcmp(t, SurfaceTypeToText((SurfaceType) i)) == 0)
		{
			s = (SurfaceType) i;
			return true;
		}
	}
	return false;
}
#pragma mark -
bool CML_convert(const char * s, BondOrder & b) {
	if (!s) return false;
	switch (s[0]) {
		case '1':
		case 'S':
			b = kSingleBond;
			break;
		case '2':
		case 'D':
			b = kDoubleBond;
			break;
		case '3':
		case 'T':
			b = kTripleBond;
			break;
		case '\0':
			b = kUnknownBond;
			break;
		case 'H':
			b = kHydrogenBond;
			break;
		case 'A':
			b = kAromaticBond;
			break;
		case 'M':
			b = kMixedBonds;
			break;
		default:
			b = kUnknownBond;
			return false;
	}
	return true;
}

const char * CML_TypetoName(short t) {
	switch (t) {
		case 1:
			return "H";
		case 2:
			return "He";
		case 3:
			return "Li";
		case 4:
			return "Be";
		case 5:
			return "B";
		case 6:
			return "C";
		case 7:
			return "N";
		case 8:
			return "O";
		case 9:
			return "F";
		case 10:
			return "Ne";
		case 11:
			return "Na";
		case 12:
			return "Mg";
		case 13:
			return "Al";
		case 14:
			return "Si";
		case 15:
			return "P";
		case 16:
			return "S";
		case 17:
			return "Cl";
		case 18:
			return "Ar";
		case 19:
			return "K";
		case 20:
			return "Ca";
		case 21:
			return "Sc";
		case 22:
			return "Ti";
		case 23:
			return "V";
		case 24:
			return "Cr";
		case 25:
			return "Mn";
		case 26:
			return "Fe";
		case 27:
			return "Co";
		case 28:
			return "Ni";
		case 29:
			return "Cu";
		case 30:
			return "Zn";
		case 31:
			return "Ga";
		case 32:
			return "Ge";
		case 33:
			return "As";
		case 34:
			return "Se";
		case 35:
			return "Br";
		case 36:
			return "Kr";
		case 37:
			return "Rb";
		case 38:
			return "Sr";
		case 39:
			return "Y";
		case 40:
			return "Zr";
		case 41:
			return "Nb";
		case 42:
			return "Mo";
		case 43:
			return "Tc";
		case 44:
			return "Ru";
		case 45:
			return "Rh";
		case 46:
			return "Pd";
		case 47:
			return "Ag";
		case 48:
			return "Cd";
		case 49:
			return "In";
		case 50:
			return "Sn";
		case 51:
			return "Sb";
		case 52:
			return "Te";
		case 53:
			return "I";
		case 54:
			return "Xe";
		case 55:
			return "Cs";
		case 56:
			return "Ba";
		case 57:
			return "La";
		case 58:
			return "Ce";
		case 59:
			return "Pr";
		case 60:
			return "Nd";
		case 61:
			return "Pm";
		case 62:
			return "Sm";
		case 63:
			return "Eu";
		case 64:
			return "Gd";
		case 65:
			return "Tb";
		case 66:
			return "Dy";
		case 67:
			return "Ho";
		case 68:
			return "Er";
		case 69:
			return "Tm";
		case 70:
			return "Yb";
		case 71:
			return "Lu";
		case 72:
			return "Hf";
		case 73:
			return "Ta";
		case 74:
			return "W";
		case 75:
			return "Re";
		case 76:
			return "Os";
		case 77:
			return "Ir";
		case 78:
			return "Pt";
		case 79:
			return "Au";
		case 80:
			return "Hg";
		case 81:
			return "Tl";
		case 82:
			return "Pb";
		case 83:
			return "Bi";
		case 84:
			return "Po";
		case 85:
			return "At";
		case 86:
			return "Rn";
		case 87:
			return "Fr";
		case 88:
			return "Ra";
		case 89:
			return "Ac";
		case 90:
			return "Th";
		case 91:
			return "Pa";
		case 92:
			return "U";
		case 93:
			return "Np";
		case 94:
			return "Pu";
		case 95:
			return "Am";
		case 96:
			return "Cm";
		case 97:
			return "Bk";
		case 98:
			return "Cf";
		case 99:
			return "Es";
		case 100:
			return "Fm";
		case 101:
			return "Md";
		case 102:
			return "No";
		case 103:
			return "Lr";
		case 104:
			return "Rf";
		case 105:
			return "Db";
		case 106:
			return "Sg";
		case 107:
			return "Bh";
		case 108:
			return "Hs";
		case 109:
			return "Mt";
		case 110:
			return "Ds";
		case 111:
			return "Rg";
		case 112:
			return "Cn";
		case 113:
			return "Uut";
		case 114:
			return "Fl";
		case 115:
			return "Uup";
		case 116:
			return "Lv";
		case 117:
			return "Uus";
		case 118:
			return "Uuo";
	//Need to handle Dummy and group attachments
	}
	return "";
}
