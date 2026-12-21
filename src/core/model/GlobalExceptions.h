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

//The following are for non-Mac systems
const int noErr = 0;
const int eofErr = -39;

class MemoryError {
	private:
		std::string	ErrorMessage;	//a copy per exception object, so copying a thrown MemoryError is safe
	public:
		MemoryError(void) {};
		MemoryError(const char *Message) : ErrorMessage(Message ? Message : "") {};
		const std::string & GetMessage(void) const {return ErrorMessage;};
};
class DataError {
	public:
		DataError(void) {};
};
class FileError {
	public:
		long	Error;
		FileError(void) {
			Error = noErr;
		};
		FileError(long err) {
			Error = err;
		};
		void WriteError(void);
};
class UserCancel {
	public:
		UserCancel(void) {};
};

#endif

