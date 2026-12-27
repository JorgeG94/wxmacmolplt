/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#ifndef __MYFILES__
#define __MYFILES__
#ifndef __BFILE__
#include "BFiles.h"
#endif
#ifndef __MyTypes__
#include "MyTypes.h"
#endif

void OpenFile(void);
OwnedBufferFile OpenDatFile(void);
long LocateKeyWord(const char *Buffer, const char * KeyWord, long length, long bytecount);
long ParseGLogLine(BufferFile * Buffer, Frame * lFrame, long numExpected, long Type, float *maxsize);
int ParseCartLine(char *Line, int *atomtype, CPoint3D *coord, CPoint3D *offset, long Mode);
/// True if a z-matrix line with this label places no atom, only a point for others to
/// refer to: X or BQ in GAMESS, XX in MOPAC, with or without a number. Xe is xenon.
bool IsDummyAtomLabel(const char * label);
int SetAtomType(const unsigned char *TestLabel);

#endif
