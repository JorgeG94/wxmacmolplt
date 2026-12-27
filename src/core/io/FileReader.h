/*
 * FileReader: parses the supported text file formats into a MoleculeData.
 *
 * The readers used to be MolDisplayWin methods although they only need the
 * molecule data, the preferences and a progress indicator. Keeping them here
 * lets files be parsed without a window, as the first step to a core library
 * independent of the UI.
 *
 * A reader that has to give up calls AbortOpen(); the caller checks Aborted()
 * afterwards and decides what to do with the window (MolDisplayWin::OpenFile
 * closes or resets it, as before).
 */

#ifndef FILEREADER_H
#define FILEREADER_H

#include "BFiles.h"
#include "MyTypes.h"
#include <functional>
#include <map>
#include <string>

class DataError;
class FileError;
class MoleculeData;
class WinPrefs;
class Progress;
namespace mmp::program {
struct Document;
}

class FileReader {
public:
	/**
	 * @param data The molecule data to fill.
	 * @param prefs Preferences used while reading (bonding, etc.).
	 * @param progress Progress indicator; may be updated and used to cancel.
	 */
	FileReader(MoleculeData * data, WinPrefs * prefs, Progress * progress)
		: MainData(data), Prefs(prefs), ProgressInd(progress), aborted(false) {}

	/**
	 * Looks up an EFP fragment definition that the file names but doesn't
	 * contain. The app searches the builder's fragment library.
	 * Gets the fragment name; on success fills in the library's name for it
	 * and its definition (the $FRAGNAME group text) and returns true.
	 */
	typedef std::function<bool (const std::string & name, std::string & libraryName,
								std::string & definition)> FragmentLookup;
	void SetFragmentLookup(FragmentLookup lookup) { fragmentLookup = lookup; }

	/// Where the data given to Read() came from. metalquicha and terco files
	/// name companion files that are looked for from there; ReadFile sets it.
	void SetSourcePath(const std::string & path) { sourcePath = path; }

	/// True if a reader gave up; AbortMessage() says why (may be empty).
	bool Aborted(void) const { return aborted; }
	const char * AbortMessage(void) const { return aborted && !abortMessage.empty() ? abortMessage.c_str() : NULL; }

	/**
	 * Reads Buffer, which holds a file of the given type, with the matching
	 * reader. CML files carry window state as well, so they are left to the
	 * caller (see ReadFile). MolPlt, GAMESS input, PDB and MDL files can't be
	 * appended to existing data, and neither can those of metalquicha and terco
	 * or GAMESS results files.
	 * @param append Add the file's frames to the existing data.
	 * @param flip Multiplier (1 or -1) for the IRC/DRC/trajectory x coordinate.
	 * @param offset Added to that x coordinate.
	 * @return The reader's result: > 0 on success, 0 on failure.
	 *
	 * A damaged or cut-off file is refused: DataError (or FileError at an
	 * unexpected end) says what is wrong. The data read so far is then not to
	 * be used, except that a failed append leaves the existing frames as they
	 * were.
	 */
	long Read(BufferFile * Buffer, TextFileType type, bool append = false,
			  long flip = 1, float offset = 0.0f);
	/// True if Read() handles this file type.
	static bool CanRead(TextFileType type);

	/**
	 * Reads the file at path: detects its type, then reads it (CML included).
	 * Errors (unreadable file, unknown type, parse failures, out of memory)
	 * give 0, with the reason in AbortMessage().
	 */
	long ReadFile(const std::string & path);

	long OpenGAMESSlog(BufferFile *Buffer, bool Append, long flip, float offset);
	/**
	 Open a GAMESS IRC file (pre 2009).
	 @param Buffer The buffer connected to the DRC file.
	 @param Append true if this file is to be appended to existing points.
	 @param flip is a multiplier for the x-coordinate (such as -1).
	 @param offset is added to the x-coordinate.
	 \return Returns 1 upon open success or 0 on error or failure to open
	 */
	long OpenGAMESSIRC(BufferFile * Buffer, bool Append, long flip, float offset);
	/**
	 Open a GAMESS DRC (aka DRP) file (pre 2009).
	 @param Buffer The buffer connected to the DRC file.
	 @param LogFile true if this is a DRC GAMESS log file, false if the .irc file.
	 @param Append true if this file is to be appended to existing points.
	 @param flip is a multiplier for the x-coordinate (such as -1).
	 @param offset is added to the x-coordinate.
	 \return Returns 1 upon open success or 0 on error or failure to open
	 */
	long OpenGAMESSDRC(BufferFile * Buffer, bool LogFile, bool Append,
						long flip, float offset);
	/**
	 Open a GAMESS trajectory file.
	 @param Buffer The buffer connected to the TRJ file.
	 @param Append true if this file is to be appended to existing points.
	 @param flip is a multiplier for the x-coordinate (such as -1).
	 @param offset is added to the x-coordinate.
	 \return Returns 1 upon open success or 0 on error or failure to open
	 */
	long OpenGAMESSTRJ(BufferFile * Buffer, bool Append, long flip, float offset);
	long OpenXYZFile(BufferFile * Buffer);
	/**
	 * Parses the Protein Databank Format (just atoms).
	 * @param Buffer A BufferFileObject which the PDB file is buffered into
	 * @return Returns 1 upon open success or 0 on error or failure to open
	 */
	long OpenPDBFile(BufferFile * Buffer);
	/**
	 * Parses the MDL Mol Format (just atoms).
	 * @param Buffer A BufferFileObject which the MDL mol file is buffered into
	 * @return Returns 1 upon open success or 0 on error or failure to open
	 */
	long OpenMDLMolFile(BufferFile * Buffer);
	/**
	 Open a GAMESS input or ".INP" format file.
	 @param Buffer The buffer connected to the INP file.
	 */
	long OpenGAMESSInput(BufferFile * Buffer);
	long OpenMolPltFile(BufferFile * Buffer);
	long OpenMoldenFile(BufferFile * Buffer);
	/**
	 Open a Molekel or ".MKL" format file.
	 @param Buffer The buffer connected to the MKL file.
	 \return Returns 1 upon open success or 0 on error or failure to open
	 */
	long OpenMKLFile(BufferFile * Buffer);
	/**
	 Open a MOPAC ".MOP" or archive ".ARC" file.
	 @param Buffer The buffer connected to the MOP file.
	 @param fileType char designating which file extension is used
	 \return Returns 1 upon open success or 0 on error or failure to open
	*/
	long OpenMOPACFile(BufferFile * Buffer, TextFileType fileType);
	/// Open a metalquicha or terco file.
	long OpenProgramFile(BufferFile * Buffer, TextFileType fileType);

	/// What to tell the user about a file that Read() refused with this exception.
	static std::string DamageMessage(const DataError & error);
	static std::string DamageMessage(const FileError & error);

private:
	/// Read(), without undoing an append that fails.
	long ReadAs(BufferFile * Buffer, TextFileType type, bool append, long flip, float offset);
	/// Fill the molecule data from a parsed metalquicha or terco file.
	void AddDocument(const mmp::program::Document & document);
	long ParseSIMMOMLogFile(BufferFile * Buffer, long EnergyPos);
	/**
	 * Called by the GAMESS log file code to specifically handle IRC type log files.
	 * @param Buffer The file buffer to parse.
	 * @param flip Indicator that the IRC distance should be multiplied by -1.
	 * @param offset Amount to offset the transition state for the IRC.
	 * @param NumOccAlpha number of alpha occupied orbitals.
	 * @param NumOccBeta Number of beta occupied orbitals.
	 * @param NumFragmentAtoms Number of EFP style atoms.
	 */
	long OpenGAMESSIRCLog(BufferFile * Buffer, long flip, float offset,
					  long NumOccAlpha, long NumOccBeta, long NumFragmentAtoms);
	/**
	 * Called by the GAMESS log file code to specifically handle GlobOp type log files.
	 * @param Buffer The file buffer to parse.
	 * @param NumOccAlpha number of alpha occupied orbitals.
	 * @param NumOccBeta Number of beta occupied orbitals.
	 * @param NumFragmentAtoms Number of EFP style atoms.
	 */
	long OpenGAMESSGlobOpLog(BufferFile * Buffer, long NumOccAlpha, long NumOccBeta,
							 long NumFragmentAtoms);

	/// Looks up an effective fragment definition in the molecule, then with
	/// the fragment lookup (adding it to the molecule if found there).
	std::map<std::string, EFrag>::const_iterator FindFragmentDef(std::string fragName);

	/// Give up reading; the caller handles the window (see Aborted()).
	void AbortOpen(const char * msg) {
		aborted = true;
		abortMessage = msg ? msg : "";
	}

	MoleculeData *	MainData;
	WinPrefs *		Prefs;
	Progress *		ProgressInd;
	bool			aborted;
	std::string		abortMessage;
	FragmentLookup	fragmentLookup;
	std::string sourcePath;
};

#endif
