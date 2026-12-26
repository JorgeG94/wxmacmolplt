/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	GlobalExceptions.h

	Declarations of the classes which might be 'thrown' and caught within
	MacMolPlt.
	
	Brett Bode 4/1998
	BMB 1/2001 Added UserCancel class to handle user aborts of long operations
*/

//Global exceptions types

#ifndef __GLOBAL_EXCEPTIONS_H__
#define __GLOBAL_EXCEPTIONS_H__

#include <string>

#include "CoreError.h"

//The following are for non-Mac systems
const int noErr = 0;
const int eofErr = -39;

//MemoryError, DataError and FileError are failures and derive from mmp::Error,
//so a catch (const std::exception &) sees them too: put handlers for them first.
class MemoryError : public mmp::Error {
private:
	std::string ErrorMessage; //a copy per exception object, so copying a thrown MemoryError is safe
public:
	MemoryError(void) : mmp::Error("out of memory") {};
	MemoryError(const char * Message)
		: mmp::Error(Message && *Message ? Message : "out of memory"),
		  ErrorMessage(Message ? Message : "") {};
	/// The message given to the constructor, empty if there was none.
	const std::string & GetMessage(void) const { return ErrorMessage; };
};
class DataError : public mmp::Error {
public:
	DataError(void) : DataError("unreadable or inconsistent data") {};
	/// what says what is wrong with the data and, for a file, where.
	explicit DataError(const std::string & what) : mmp::Error(what) {};
};
class FileError : public mmp::Error {
public:
	long Error;
	FileError(void) : FileError(noErr) {};
	FileError(long err)
		: FileError(err, err == eofErr ? std::string("unexpected end of file")
									   : "file error " + std::to_string(err)) {};
	FileError(long err, const std::string & what) : mmp::Error(what), Error(err) {};
	void WriteError(void) const;
};
//Not an mmp::Error: the user asked to stop, nothing failed.
class UserCancel {
	public:
		UserCancel(void) {};
};

#endif

