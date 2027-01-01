// Traj_CharmmDcd
#include <cmath>   // for cos, acos
#include <cstring> // memset
#include "Traj_CharmmDcd.h"
#include "Topology.h"
#include "ArgList.h"
#include "Frame.h"
#include "Constants.h"
#include "CpptrajStdio.h"
#include "ByteRoutines.h"

// CONSTRUCTOR
Traj_CharmmDcd::Traj_CharmmDcd() :
  dcdatom_(0),
  dcdframes_(0),
  isBigEndian_(false),
  is64bit_(false),
  isVel_(false),
  blockSize_(4),
  dcd_dim_(3),
  boxBytes_(0),
  frame1Bytes_(0),
  frameNBytes_(0),
  coordinate_size_(0),
  nfixedat_(0),
  nfreeat_(0),
  charmmCellType_(UNKNOWN),
  freeat_(0),
  freexyz_(0),
  xcoord_(0),
  ycoord_(0),
  zcoord_(0),
  timeStep_(0),
  stepsBetweenFrames_(0),
  initialStep_(0),
  versionNumber_(0)
{}

// DESTRUCTOR
Traj_CharmmDcd::~Traj_CharmmDcd() {
  if (freeat_!=0) delete[] freeat_;
  if (freexyz_!=0) delete[] freexyz_;
  if (xcoord_!=0) delete[] xcoord_;
}

/** From charmm consta_ltm.F90 */
const double Traj_CharmmDcd::CHARMMTIME_TO_PS_ = 4.88882129e-02;

static inline bool CORD_32BIT(const unsigned char* buffer) {
  if (buffer[4] == 'C' && buffer[5] == 'O' && buffer[ 6] == 'R' && buffer[ 7] == 'D')
    return true; // 32 bit
  return false;
}

static inline bool CORD_64BIT(const unsigned char* buffer) {
  if (buffer[8] == 'C' && buffer[9] == 'O' && buffer[10] == 'R' && buffer[11] == 'D')
    return true; // 64 bit
  return false;
}

static inline bool VELD_32BIT(const unsigned char* buffer) {
  if (buffer[4] == 'V' && buffer[5] == 'E' && buffer[ 6] == 'L' && buffer[ 7] == 'D')
    return true; // 32 bit
  return false;
}

static inline bool VELD_64BIT(const unsigned char* buffer) {
  if (buffer[8] == 'V' && buffer[9] == 'E' && buffer[10] == 'L' && buffer[11] == 'D')
    return true; // 64 bit
  return false;
}

/** Charmm DCD is 32 or 64 bit int (84) followed by 'CORD' for coordinates or
  * 'VELD' for velocities. Determine endianness and bit size.
  */
bool Traj_CharmmDcd::ID_TrajFormat(CpptrajFile& fileIn) {
  byte8 firstbyte;
  unsigned char buffer[12];
  memset(buffer, ' ', 12);
  if (fileIn.OpenFile()) return false;
  if (fileIn.Read(buffer, 12) != 12) return false;
  fileIn.CloseFile();
  // If the second 4 or last 4 chars are C O R D or V E L D, charmm DCD
  if (CORD_32BIT(buffer)) {
    is64bit_ = false;
    isVel_ = false;
    firstbyte.i[1] = 0;
    blockSize_ = 4; 
  } else if (CORD_64BIT(buffer)) {
    is64bit_ = true;
    isVel_ = false;
    blockSize_ = 8;
  } else if (VELD_32BIT(buffer)) {
    is64bit_ = false;
    isVel_ = true;
    firstbyte.i[1] = 0;
    blockSize_ = 4;
  } else if (VELD_64BIT(buffer)) {
    is64bit_ = true;
    isVel_ = true;
    blockSize_ = 8;
  } else
    return false; // CORD/VELD not found.
  // Determine 32/64 bit
  memcpy(firstbyte.c, buffer, blockSize_ * sizeof(unsigned char));
  if (firstbyte.i[0] == 84)
    isBigEndian_ = false;
  else {
    // Swap bytes
    if (is64bit_)
      //endian_swap( firstbyte.i, 2 );
      endian_swap8( firstbyte.i, 1 );
    else
      endian_swap( firstbyte.i, 1 );
    if (firstbyte.i[0] == 84)
      isBigEndian_ = true;
    else
      return false;
  }
  return true; 
}

// Traj_CharmmDcd::openTrajin()
int Traj_CharmmDcd::openTrajin() {
  // Always read past the DCD header
  if (file_.OpenFile()) return 1;
  if (readDcdHeader()) return 1; 
  return 0;
}

// Traj_CharmmDcd::closeTraj()
/** Close the trajectory. If not reading, update the frame count
  * Header begins with header size, which could be a 4 bit or 8 bit number
  * depending on the size of an integer, followed by CORD. The number of 
  * frames is right after that so seek to size of int + 4.
  */
void Traj_CharmmDcd::closeTraj() {
//  byte8 framecount;
  if (file_.IsOpen() && file_.Access() != CpptrajFile::READ) {
    file_.CloseFile();
    file_.OpenFile(CpptrajFile::UPDATE);
    writeDcdHeader(dcdframes_);
//    file_.Seek( blockSize_+4 );
//    framecount.i[1] = 0;
//    framecount.i[0] = dcdframes_;
    if (debug_>0) mprintf("\tDEBUG: Updated DCD frame count is %i\n", dcdframes_);
    // NOTE: Here we are ensuring that ONLY 4 bytes are written. This could
    //       overflow for large # of frames.
//    file_.Write(framecount.c,sizeof(unsigned char)*4); 
  }
  file_.CloseFile();
}

// ---------- Byte Swapping Routines -------------------------------------------
/*inline void endian_swap(unsigned int& x)
{
    x = (x>>24) | 
        ((x<<8) & 0x00FF0000) |
        ((x>>8) & 0x0000FF00) |
        (x<<24);
}*/
/*inline void endian_swap8(unsigned __int64& x)
{
    x = (x>>56) | 
        ((x<<40) & 0x00FF000000000000) |
        ((x<<24) & 0x0000FF0000000000) |
        ((x<<8)  & 0x000000FF00000000) |
        ((x>>8)  & 0x00000000FF000000) |
        ((x>>24) & 0x0000000000FF0000) |
        ((x>>40) & 0x000000000000FF00) |
        (x<<56);
}*/
// -----------------------------------------------------------------------------

// Traj_CharmmDcd::ReadBlock()
/** Read readByte number of bytes, convert to integer. If expected
  * is not -1, check that the integer matches expected.
  * Return the integer read on success, -1 on failure.
  */
int Traj_CharmmDcd::ReadBlock(int expected) {
  byte8 INbyte;
  // Read size of block
  INbyte.i[1] = 0;
  if (file_.Read(INbyte.c, sizeof(unsigned char)*blockSize_) < 1) {
    mprinterr("Error: Could not read block from DCD.\n");
    return -1;
  }
  // Swap endianness if necessary
  if (isBigEndian_) {
    if (is64bit_) 
      endian_swap( INbyte.i, 2 );
    else
      endian_swap( INbyte.i, 1 );
  }
  // Sum
  int val = INbyte.i[0] + INbyte.i[1];
  // If specified, check that this matches expected value
  if (expected != -1) {
    if ( val != expected ) {
      mprinterr("Error: Expected DCD block size of %i, got %i\n",expected,val);
      return -1;
    }
  }
  return val;
}

// Traj_CharmmDcd::WriteBlock()
/** Write given integer to charmm file. For now dont worry about the
  * endianness (use OS default).
  */
int Traj_CharmmDcd::WriteBlock(int blocksize) {
  byte8 OUTbyte;
  OUTbyte.i[1] = 0;
  OUTbyte.i[0] = blocksize;
  if (file_.Write(OUTbyte.c, sizeof(unsigned char)*blockSize_)) return 1;
  return 0;
}

/** Allocate space for coordinate reads/writes. */
void Traj_CharmmDcd::AllocateCoords() {
  coordinate_size_ = (size_t)dcdatom_ * sizeof(float);
  if (xcoord_ != 0) delete[] xcoord_;
  xcoord_ = new float[ 3 * dcdatom_ ];
  ycoord_ = xcoord_ + dcdatom_;
  zcoord_ = ycoord_ + dcdatom_;
}

void Traj_CharmmDcd::setFrameSizes() {
  size_t dimBytes = dcd_dim_ * sizeof(float);
  size_t extraBytes;
  if (is64bit_)
    extraBytes = 4;
  else
    extraBytes = 2;
  frame1Bytes_ = (((size_t) dcdatom_ + extraBytes) * dimBytes) + boxBytes_;
  frameNBytes_ = (((size_t) nfreeat_ + extraBytes) * dimBytes) + boxBytes_;
}

void Traj_CharmmDcd::ReadHelp() {
  mprintf("\tshape      : Force reading of box info as CHARMM shape matrix (XX XY YY XZ YZ ZZ).\n"
          "\tnamdcell   : Force reading of box info as NAMD unit cell (X cos(g) Y cos(b) cos(a) Z).\n"
          "\tcharmmcell : Force reading of box info as old CHARMM unit cell (X Y Z a b g).\n");
}

/** Process read arguments. */
int Traj_CharmmDcd::processReadArgs(ArgList& argIn) {
  if (argIn.hasKey("ucell") || argIn.hasKey("namdcell"))
    charmmCellType_ = NAMD;
  else if (argIn.hasKey("charmmcell"))
    charmmCellType_ = CHARMM;
  else if (argIn.hasKey("shape"))
    charmmCellType_ = SHAPE;
  else
    charmmCellType_ = UNKNOWN;
  return 0;
}

// Traj_CharmmDcd::setupTrajin()
int Traj_CharmmDcd::setupTrajin(FileName const& fname, Topology* trajParm)
{
  if (file_.SetupRead( fname, debug_ )) return TRAJIN_ERR;
  // Call openTrajin, which will open and read past the DCD header.
  if ( openTrajin() ) return TRAJIN_ERR;
  // Warn if # atoms in parm does not match
  if (trajParm->Natom() != dcdatom_) {
    mprinterr("Error: # atoms in DCD file (%i) does not match # atoms in parm %s (%i)\n",
              dcdatom_, trajParm->c_str(), trajParm->Natom());
    return TRAJIN_ERR;
  }
  // Allocate space for coordinate reads.
  AllocateCoords();
  // DCD file may have less frames than is stored in the header.
  // Check the file size against the reported number of frames.
  size_t file_size = (size_t)file_.UncompressedSize();
  if (file_size > 0) {
    setFrameSizes();
    // Header size should be current position after open, which automatically
    // reads DCD header.
    headerBytes_ = (size_t)file_.Tell();
    if (debug_ > 0) mprintf("DEBUG:\tDCD header bytes= %zu  frame1= %zu  frameN= %zu\n",
                            headerBytes_, frame1Bytes_, frameNBytes_);
    file_size = file_size - headerBytes_ - frame1Bytes_;
    if ( (file_size % frameNBytes_) != 0 ) {
      mprintf("Warning: %s: Number of frames in DCD file could not be accurately determined.\n"
              "Warning:  File may be corrupted.\n", file_.Filename().base());
    }
    int nframes = (int)(file_size / frameNBytes_) + 1; // +1 for first frame
    if (nframes != dcdframes_) {
      mprintf("Warning: %s: Reported number of frames in DCD file is %i,\n",
              file_.Filename().base(), dcdframes_);
      mprintf("Warning:\tactual number of frames is %i. Only reading %i frames.\n",
              nframes, nframes);
      dcdframes_ = nframes;
    }
  } else {
    mprintf("Warning: Uncompressed size could not be determined. This is normal for\n");
    mprintf("Warning: bzip2 files. Cannot check # of frames. Will try to read %i\n",dcdframes_);
  }
  // Load box info so that it can be checked.
  //double box[6];
  //memset( box, 0, 6*sizeof(double));
  Box box;
  if (boxBytes_) {
    double boxtmp[6];
    if (setupBox( boxtmp )) return TRAJIN_ERR;
    if (charmmCellType_ == SHAPE) {
      //mprintf("\tVersion >= 22; assuming shape matrix is stored.\n");
      box.SetupFromShapeMatrix( boxtmp );
    } else {
      //mprintf("\tVersion < 22; assuming X-aligned cell.\n");
      box.SetupFromXyzAbg( boxtmp );
    }
  }
  // Set traj info: No velocity or temperature, but has time.
  SetCoordInfo( CoordinateInfo( box, false, false, true ) );
  // If there are fixed atoms read the first frame now. The frames after that
  // only contain the free atoms. The file is at the coords of the first frame.
  if (nfixedat_ != 0) {
    if (freexyz_ != 0) delete[] freexyz_;
    freexyz_ = new float[ 3 * (size_t)nfreeat_ ];
    if (readCoords(xcoord_, dcdatom_)) {
      mprinterr("Error: Could not read the first frame of DCD file with fixed atoms.\n");
      return TRAJIN_ERR;
    }
  }
  closeTraj();
  return dcdframes_;
}

// Traj_CharmmDcd::readDcdHeader()
/** Read the header of a DCD file. Determine the endianness and bit size.
  * File must have already been opened. Return 1 on error, 0 on success.
  */
// TODO: Check if sizeof(int) is portable or if should be int32_t
int Traj_CharmmDcd::readDcdHeader() {
  // Endianness and 32/64 bit is determined in ID_TrajFormat. Read past
  // blockSize + 4 bytes (32/64 bit 84 + CORD).
  file_.Seek( blockSize_ + 4 );
  // ********** Step 1 - Read the rest of the first header block
  headerbyte buffer;
  if (file_.Read(buffer.c, sizeof(unsigned char)*80) < 1) {
    mprinterr("Error: Could not buffer DCD header.\n");
    return 1;
  }
  if (isBigEndian_) endian_swap(buffer.i, 20);
  // Print ICNTRL variables for debugging
  if (debug_>1) {
    for (int i=0; i < 20; i++) 
      mprintf("\ticntrl[%i]= %i\n",i,buffer.i[i]  );
  }
  // Make sure this is Charmm format; last integer in the header should not
  // be zero.
  if ( buffer.i[19] != 0 ) {
    if (debug_>0) mprintf("\tCharmm DCD\n");
    // Check for Charmm-specific flags
    //if ( buffer.i[10] != 0 ) dcdExtraBlock = true;
    if ( buffer.i[11] != 0 ) 
      dcd_dim_ = 4;
    else
      dcd_dim_ = 3;
  } else {
    mprinterr("\tNon-charmm DCD - currently unsupported.\n");
    return 1;
  }
  // Number of sets
  dcdframes_ = buffer.i[0];
  // Starting timestep
  //int istart = buffer.i[1];
  // Number of steps between frames
  //int nsavc  = buffer.i[2];
  // Number of fixed atoms
  nfixedat_  = buffer.i[8];
  // Version number - used to check box
  versionNumber_ = buffer.i[19];
  // Box information
  if (buffer.i[10] != 0) {
    boxBytes_ = 48 + (2 * blockSize_); // 6(crds) * 8(double) + (hdr) + (end hdr)
    // Charmm version >= 22 stores shape matrix instead of unit cell
//    if (charmmCellType_ == UNKNOWN) {
//      if (buffer.i[19] >= 22) {
//        charmmCellType_ = SHAPE;
//      } else
//        charmmCellType_ = CHARMM;
//    } else {
    if (charmmCellType_ != UNKNOWN) {
      // Box info type was specified by option.
      if (buffer.i[19] >= 22 && charmmCellType_ != SHAPE)
        mprintf("Warning: CHARMM version is >= 22 but an option other than 'shape' was specified.\n");
    }
  } else
    boxBytes_ = 0;
  // Timestep - convert from AKMA to ps
  timeStep_ = (double)(buffer.f[9]) * CHARMMTIME_TO_PS_;
  stepsBetweenFrames_ = buffer.i[2];
  initialStep_= buffer.i[1];
  if (debug_>0) {
    mprintf("\tTimestep is %f ps\n", timeStep_);
    mprintf("\tSteps between frames is %i\n", stepsBetweenFrames_);
    mprintf("\tStarting step is %i\n", initialStep_);
  }
  // Read end size of first block, should also be 84
  if (ReadBlock(84)<0) return 1;
  // ********** Step 2 - Read title block
  // Read title block size
  int ntitle;
  std::string title;
  char dcdtitle[81];
  dcdtitle[80]='\0';
  int titleSize = ReadBlock(-1);
  if (titleSize < 0) return 1;
  // Read titles    
  if (debug_>1) mprintf("\tTitle block size %i\n",titleSize);
  if ( ((titleSize - 4) % 80) == 0 ) {
    // Read ntitle
    if (file_.Read(&ntitle,sizeof(int)) < 1) {
      mprintf("Error: DCD Reading ntitle.\n");
      return 1;
    }
    if (isBigEndian_) endian_swap(&ntitle,1);
    if (debug_>1) mprintf("\tNtitle %i\n",ntitle);
    for (int i=0; i < ntitle; i++) {
      file_.Read(dcdtitle,sizeof(char)*80);
      if (debug_>0) mprintf("\tTitle%i: [%s]\n",i+1,dcdtitle);
      title += dcdtitle;
    }
    SetTitle( title );
  }
  // Read title end block size
  if (ReadBlock(titleSize)<0) return 1;
  // ********** Step 3 - Read in natoms 
  // Read in next block size, should be 4
  if (ReadBlock(4)<0) return 1;
  // Read in number of atoms
  if (file_.Read(&dcdatom_,sizeof(int)) < 1) {
    mprintf("Error: DCD reading natom.\n");
    return 1;
  }
  if (isBigEndian_) endian_swap(&dcdatom_,1);
  if (debug_>0) mprintf("\tNatom %i\n",dcdatom_);
  // Read in end block size, should also be 4
  if (ReadBlock(4)<0) return 1;
  // ********** Step 4 - Read in free atom indices if necessary
  // Calculate number of free atoms (#total - #fixed)
  nfreeat_ = dcdatom_ - nfixedat_;
  // If number of fixed atoms not 0, need to read list of free atoms.
  if (nfixedat_ != 0) {
    if (nfixedat_ < 0 || nfreeat_ < 1) {
      mprinterr("Error: Invalid number of fixed atoms in DCD file (%i of %i atoms).\n",
                nfixedat_, dcdatom_);
      return 1;
    }
    mprintf("\tNumber of free atoms %i\n",nfreeat_);
    // Allocate space for nfreat atom indices
    if (freeat_ != 0) delete[] freeat_;
    freeat_ = new int[ nfreeat_ ];
    // Read index array size
    if (ReadBlock(nfreeat_ * 4) < 0) return 1;
    // Read index array
    if (file_.Read( freeat_, sizeof(int)*nfreeat_) < 1) {
      mprinterr("Error reading DCD free atom index array.\n");
      return 1;
    }
    if (isBigEndian_) endian_swap(freeat_, nfreeat_);
    for (int i = 0; i != nfreeat_; i++) {
      if (freeat_[i] < 1 || freeat_[i] > dcdatom_) {
        mprinterr("Error: Free atom index %i in DCD file is out of range.\n", freeat_[i]);
        return 1;
      }
    }
    // Read end index array size
    if (ReadBlock(nfreeat_ * 4) < 0) return 1;
  }
  return 0;
}

/** Convert 'cos( angle in radians)' back to degrees. Trap 0 (90 degrees)
  * for numerical stability.
  */
static inline double CosRadToDeg( double BoxInRad ) {
  if ( BoxInRad == 0 )
    return 90.0;
  return acos( BoxInRad ) * Constants::RADDEG;
}

/** Called if the box type is unknown. Try to figure out what kind of
  * box parameters we actually have.
  */
int Traj_CharmmDcd::setupBox(double* boxtmp) {
  if ( ReadBlock(48) < 0) return 1;
  file_.Read(boxtmp, sizeof(double)*6);
  if (isBigEndian_) endian_swap8(boxtmp,6);
  if ( ReadBlock(-1) < 0) return 1;
  if (debug_ > 0) mprintf("DEBUG: Raw box values: %g %g %g %g %g %g\n", boxtmp[0], boxtmp[1], boxtmp[2], boxtmp[3], boxtmp[4], boxtmp[5]);
  // Test shape matrix
  if (charmmCellType_ == UNKNOWN || charmmCellType_ == SHAPE) {
    int nIssues = 0;
    Box testBox;
    double shape[6];
    for (int i = 0; i < 6; i++) shape[i] = 0;
    Box::CheckType check;
    testBox.SetupFromShapeMatrix( boxtmp, check );
    // NAMD stores a pseudo-shape matrix that fails for non-orthogonal cells.
    // Check if a non-orthogonal cell has angles close to but not quite 90 deg.
    Box::CellShapeType boxShape = testBox.CellShape();
    if (boxShape != Box::CUBIC && boxShape != Box::TETRAGONAL && boxShape != Box::ORTHORHOMBIC) {
      if (debug_ > 0) testBox.PrintDebug("DCD Shape Matrix Check"); // DEBUG
      double deltaA = fabs( 90.0 - testBox.Param(Box::ALPHA) );
      double deltaB = fabs( 90.0 - testBox.Param(Box::BETA) );
      double deltaG = fabs( 90.0 - testBox.Param(Box::GAMMA) );
      if ( deltaA > Constants::SMALL && deltaA < 1.0 &&
           deltaB > Constants::SMALL && deltaB < 1.0 &&
           deltaG > Constants::SMALL && deltaG < 1.0 )
      {
        if (charmmCellType_ != UNKNOWN) {
          mprintf("Warning: Cell is non-orthogonal but all angles from the symmetric shape\n"
                  "Warning: matrix are close to 90 deg (%g %g %g).\n",
                  testBox.Param(Box::ALPHA), testBox.Param(Box::BETA), testBox.Param(Box::GAMMA));
          mprintf("Warning: If this trajectory is from NAMD with a non-orthogonal cell\n"
                  "Warning: the 'namdcell' option must be used since NAMD does not store\n"
                  "Warning: the actual symmetric shape matrix.\n");
        } else {
          // User has not specified box; this is likely a NAMD DCD with non-orthogonal cell
          check = Box::BOX_IS_SKEWED;
        }
      }
    }
    if (check != Box::BOX_OK) {
      nIssues = 1;
    } else {
      shape[0] = testBox.UnitCell()[0];
      shape[1] = testBox.UnitCell()[1];
      shape[2] = testBox.UnitCell()[4];
      shape[3] = testBox.UnitCell()[2];
      shape[4] = testBox.UnitCell()[5];
      shape[5] = testBox.UnitCell()[8];
      if (!testBox.Is_Symmetric()) {
        if (charmmCellType_ == SHAPE)
          mprintf("Warning: Shape matrix specified but is not symmetric.\n");
        nIssues = 1;
      } else {
        if (fabs(boxtmp[0] - shape[0]) > Constants::SMALL) nIssues++; // XX
        if (fabs(boxtmp[1] - shape[1]) > Constants::SMALL) nIssues++; // XY
        if (fabs(boxtmp[2] - shape[2]) > Constants::SMALL) nIssues++; // YY
        if (fabs(boxtmp[3] - shape[3]) > Constants::SMALL) nIssues++; // XZ
        if (fabs(boxtmp[4] - shape[4]) > Constants::SMALL) nIssues++; // YZ
        if (fabs(boxtmp[5] - shape[5]) > Constants::SMALL) nIssues++; // ZZ
      }
    }
    if (nIssues == 0) {
      if (charmmCellType_ == UNKNOWN)
        mprintf("\tSymmetric shape matrix detected.\n");
      charmmCellType_ = SHAPE;
    } else if (charmmCellType_ == SHAPE)
      mprintf("Warning: Shape matrix specified but bad elements detected.\n"
              "Warning: Original matrix : %g %g %g %g %g %g\n"
              "Warning: Test matrix     : %g %g %g %g %g %g\n",
              boxtmp[0], boxtmp[1], boxtmp[2], boxtmp[3], boxtmp[4], boxtmp[5],
              shape[0], shape[1], shape[2], shape[3], shape[4], shape[5]);
  }
  // Test NAMD unit cell
  if (charmmCellType_ == UNKNOWN || charmmCellType_ == NAMD) {
    //mprintf("DEBUG: NAMD unit cell test, celltype %i\n", (int)charmmCellType_);
    // Expect that values are stored as X, gamma, Y, beta, alpha, Z
    //                                  0  1      2  3     4      5
    // Will need to resort them as expected by Box (X Y Z alpha beta gamma)
    double newbox[6];
    newbox[0] = boxtmp[0];
    newbox[1] = boxtmp[2];
    newbox[2] = boxtmp[5];
    // Since NAMD stores the box angles as cos(angle), determine if the angle values are bounded between -1 and 1.
    if ( boxtmp[4] >= -1 && boxtmp[4] <= 1 &&
         boxtmp[3] >= -1 && boxtmp[3] <= 1 &&
         boxtmp[1] >= -1 && boxtmp[1] <= 1    )
    {
      if (charmmCellType_ == UNKNOWN)
        mprintf("\tNAMD unit cell detected.\n");
      charmmCellType_ = NAMD;
      // Convert the angles back to degrees
      newbox[3] = CosRadToDeg( boxtmp[4] );
      newbox[4] = CosRadToDeg( boxtmp[3] );
      newbox[5] = CosRadToDeg( boxtmp[1] );
      if (debug_ > 0) mprintf("DEBUG: angles in degrees: %g %g %g\n", newbox[3], newbox[4], newbox[5]);
    } else if (charmmCellType_ == NAMD) {
      mprintf("Warning: NAMD unit cell specified but cos(angle) values not bounded by -1, 1\n",
              "Warning: Values: %g %g %g\n", boxtmp[4], boxtmp[3], boxtmp[1]);
      // Assume the angles are already in degrees
      newbox[3] = boxtmp[4];
      newbox[4] = boxtmp[3];
      newbox[5] = boxtmp[1];
    }
    if (charmmCellType_ == NAMD) {
      // Set with re-ordered (and possibly converted) values
      for (int i = 0; i < 6; i++)
        boxtmp[i] = newbox[i];
    }
  }
  // Test CHARMM unit cell
  if (charmmCellType_ == UNKNOWN || charmmCellType_ == CHARMM) {
    int nIssues = 0;
    for (int i = 0; i < 6; i++) {
      if (boxtmp[i] < Constants::SMALL)
        nIssues++;
    }
    if (nIssues == 0) {
      if (charmmCellType_ == UNKNOWN)
        mprintf("\tCHARMM unit cell detected.\n");
      charmmCellType_ = CHARMM;
    } else if (charmmCellType_ == CHARMM) {
      mprintf("Warning: CHARMM unit cell specified but bad box values detected.\n"
              "Warning: Box values (XYZ, ABG) : %g %g %g Ang., %g %g %g deg.\n",
              boxtmp[0], boxtmp[1], boxtmp[2], boxtmp[3], boxtmp[4], boxtmp[5]);
    }
  }
  // Fallback to version number if detection failed
  // Charmm version >= 22 stores shape matrix instead of unit cell
  if (charmmCellType_ == UNKNOWN && versionNumber_ > 0) {
    mprintf("Warning: Box not detected; determining box from trajectory version number.\n");
    if (versionNumber_ >= 22) {
      mprintf("Warning: Version >= 22 (%i); assuming symmetric shape matrix is stored.\n", versionNumber_);
      charmmCellType_ = SHAPE;
    } else {
      mprintf("Warning: Version < 22 (%i); assuming unit cell (XYZ ABG) is stored.\n", versionNumber_);
      charmmCellType_ = CHARMM;
    }
  }
  return 0;
}

// Traj_CharmmDcd::ReadBox()
int Traj_CharmmDcd::ReadBox(double* boxtmp) {
  if ( ReadBlock(48) < 0) return 1;
  file_.Read(boxtmp, sizeof(double)*6);
  if (isBigEndian_) endian_swap8(boxtmp,6);
  if ( ReadBlock(-1) < 0) return 1;
  if (charmmCellType_ == NAMD) {
    // Expect that values are stored as X, gamma, Y, beta, alpha, Z
    // Box lengths
    double box[6];
    box[0] = boxtmp[0];
    box[1] = boxtmp[2];
    box[2] = boxtmp[5];
    /** Some versions of NAMD store the box angles
      * as cos(angle), so convert angle back to degrees if all of the angles are
      * bounded between -1 and 1.
      */
    if ( boxtmp[4] >= -1 && boxtmp[4] <= 1 &&
         boxtmp[3] >= -1 && boxtmp[3] <= 1 &&
         boxtmp[1] >= -1 && boxtmp[1] <= 1    )
    {
      // Angles are cos(angle)
      box[3] = CosRadToDeg( boxtmp[4] );
      box[4] = CosRadToDeg( boxtmp[3] );
      box[5] = CosRadToDeg( boxtmp[1] );
    } else {
      // They are already in degrees.
      box[3] = boxtmp[4];
      box[4] = boxtmp[3];
      box[5] = boxtmp[1];
    }
    //boxOut.SetupFromXyzAbg( box );
    boxtmp[0] = box[0];
    boxtmp[1] = box[1];
    boxtmp[2] = box[2];
    boxtmp[3] = box[3];
    boxtmp[4] = box[4];
    boxtmp[5] = box[5];
    //mprintf("DEBUG: charmm box read ucell: %f %f %f %f %f %f\n", boxtmp[0], boxtmp[1], boxtmp[2], boxtmp[3], boxtmp[4], boxtmp[5]);
  }
  return 0;
}

// Traj_CharmmDcd::seekToFrame()
void Traj_CharmmDcd::seekToFrame(int set) {
  if (set == 0)
    file_.Seek( headerBytes_ );
  else
    file_.Seek( headerBytes_ + frame1Bytes_ + ((size_t)(set - 1) * frameNBytes_) );
}

/** Read X, Y, and Z blocks for the given number of atoms into given array. */
int Traj_CharmmDcd::readCoords(float* xyz, int natom) {
  size_t size = (size_t)natom * sizeof(float);
  // NOTE: Only checking for file errors on X read attempt - is this OK?
  for (int dim = 0; dim != 3; dim++) {
    if (ReadBlock(-1) == -1 && dim == 0) return 1;
    file_.Read(xyz + ((size_t)dim * natom), size);
    ReadBlock(-1);
  }
  // Swap little->big endian if necessary
  if (isBigEndian_) 
    endian_swap(xyz, natom*3);
  return 0;
}

/** Read coordinate section of specified frame of DCD into given array. */
int Traj_CharmmDcd::readXYZ(int set, double* xyzIn) {
  if (nfixedat_ != 0 && set > 0) {
    // Only free atoms are present. The coords of the fixed atoms from the
    // first frame (see setupTrajin) are still in the coord array.
    if (readCoords(freexyz_, nfreeat_)) return 1;
    for (int i = 0; i != nfreeat_; i++) {
      int at = freeat_[i] - 1;
      xcoord_[at] = freexyz_[i];
      ycoord_[at] = freexyz_[i + nfreeat_];
      zcoord_[at] = freexyz_[i + nfreeat_ * 2];
    }
  } else if (readCoords(xcoord_, dcdatom_))
    return 1;
  // Put xyz values into given array
  double* xyz = xyzIn;
  for (int n=0; n < dcdatom_; n++) {
    *(xyz++) = (double)xcoord_[n];
    *(xyz++) = (double)ycoord_[n];
    *(xyz++) = (double)zcoord_[n];
  }
  return 0;
}

// Traj_CharmmDcd::readFrame()
int Traj_CharmmDcd::readFrame(int set, Frame& frameIn) {
  seekToFrame( set );
  // Load box info
  if (boxBytes_ != 0) {
    double box[6];
    if (ReadBox( box )) return 1;
    if (charmmCellType_ == SHAPE)
      frameIn.ModifyBox().AssignFromShapeMatrix( box );
    else
      frameIn.ModifyBox().AssignFromXyzAbg( box );
  }
  // Calculate time
  int step = initialStep_ + (set * stepsBetweenFrames_);
  frameIn.SetTime( (double)step * timeStep_ );
  return readXYZ(set, frameIn.xAddress());
}

// Traj_CharmmDcd::readVelocity()
int Traj_CharmmDcd::readVelocity(int set, Frame& frameIn) {
  seekToFrame( set );
  // Load box info
  if (boxBytes_ != 0) {
    double box[6];
    if (ReadBox( box )) return 1;
    if (charmmCellType_ == SHAPE)
      frameIn.ModifyBox().AssignFromShapeMatrix( box );
    else
      frameIn.ModifyBox().AssignFromXyzAbg( box );
  }
  return readXYZ(set, frameIn.vAddress());
}

// Traj_CharmmDcd::WriteHelp()
void Traj_CharmmDcd::WriteHelp() {
  mprintf("\tx64        : Use 8 byte block size (default 4 bytes).\n"
          "\tveltraj    : Write velocity trajectory instead of coordinates.\n"
          "\tdt         : Set trajectory time step in ps.\n"
          "\tnstep      : # steps between frames.\n"
          "\tstep0      : Initial step.\n"
          "\tshape      : Force writing box info as CHARMM shape matrix (XX XY YY XZ YZ ZZ).\n"
          "\tnamdcell   : Force writing box info as NAMD unit cell (X cos(g) Y cos(b) cos(a) Z).\n"
          "\tcharmmcell : Force writing box info as old CHARMM unit cell (X Y Z a b g).\n"
         );
}

// Traj_CharmmDcd::processWriteArgs()
int Traj_CharmmDcd::processWriteArgs(ArgList& argIn, DataSetList const& DSLin) {
  // Default is to write 32 bit
  is64bit_ = argIn.hasKey("x64");
  if (is64bit_)
    blockSize_ = 8;
  else
    blockSize_ = 4;
  // Determine 32 bit/64 bit block size 'if (sizeof(void*)!=4)'
  // TODO: Determine OS endianness
  isBigEndian_ = false;
  if (argIn.hasKey("ucell") || argIn.hasKey("namdcell"))
    charmmCellType_ = NAMD;
  else if (argIn.hasKey("charmmcell"))
    charmmCellType_ = CHARMM;
  else if (argIn.hasKey("shape"))
    charmmCellType_ = SHAPE;
  // See if we want to write as a velocity trajectory
  if (argIn.hasKey("veltraj"))
    isVel_ = true;
  else
    isVel_ = false;
  timeStep_ = argIn.getKeyDouble("dt", 0.001);
  stepsBetweenFrames_ = argIn.getKeyInt("nstep", 1);
  initialStep_ = argIn.getKeyInt("step0", 1);
  return 0;
}

// Traj_CharmmDcd::setupTrajout()
/** Set up the charmm dcd trajectory for writing. Write the trajectory
  * header with writeDcdHeader().
  * Size and endianness will be OS default.
  */
// TODO: Check OS endianness!
int Traj_CharmmDcd::setupTrajout(FileName const& fname, Topology* trajParm,
                                 CoordinateInfo const& cInfoIn,
                                 int NframesToWrite, bool append)
{
  if (!append) {
    SetCoordInfo( cInfoIn );
    // Check if the cell is symmetric for SHAPE, or X-aligned for UCELL
    if (CoordInfo().TrajBox().HasBox()) {
      bool box_ok = true;
      if (charmmCellType_ == UNKNOWN || charmmCellType_ == SHAPE) {
        if (!CoordInfo().TrajBox().Is_Symmetric()) {
          box_ok = false;
          mprintf("Warning: Unit cell matrix is not symmetric.\n");
          if (charmmCellType_ == UNKNOWN) {
            if (CoordInfo().TrajBox().Is_X_Aligned()) {
              mprintf("Warning: Storing 3xlengths and 3x angles instead of shape matrix in '%s'.\n", fname.base());
              charmmCellType_ = CHARMM;
              box_ok = true;
            }
          }
        } else if (charmmCellType_ == UNKNOWN) {
          // If no output cell type set yet and unit cell is symmetric, use shape matrix
          charmmCellType_ = SHAPE;
        }
      }
      if (charmmCellType_ != SHAPE) {
        if (!CoordInfo().TrajBox().Is_X_Aligned()) {
          box_ok = false;
          mprintf("Warning: Unit cell is not X-aligned.\n");
        }
      }
      if (!box_ok)
        mprintf("Warning: Box cannot be properly stored in Charmm DCD format for '%s'.\n", fname.base());
    }
    dcdatom_ = trajParm->Natom();
    // dcdframes = trajParm->parmFrames;
    dcdframes_ = 0;
    // Set up title
    if (Title().empty())
      SetTitle("Cpptraj Generated dcd file.");
    // Allocate space for atom arrays
    AllocateCoords();
    // Calculate total dcd header size so we can seek past it on subsequent opens
    // (int + 4 + (int*20) + int) + (int + int + (ntitle*80) + int) + (int + int + int)
    // (22*int) + 4 + (3*int) + 80 + (3*int)
    // (28*int) + 84
    //dcdheadersize = (28*sizeof(int)) + 84;
    if (file_.SetupWrite( fname, debug_)) return 1;
    if (file_.OpenFile()) return 1;
    if (writeDcdHeader(0)) return 1;
  } else {
    if ( setupTrajin( fname, trajParm ) == TRAJIN_ERR ) return 1;
    mprintf("\tAppending to DCD file starting at frame %i\n", dcdframes_);
    // Re-open for appending
    if (file_.SetupAppend( fname, debug_ )) return 1;
    if (file_.OpenFile()) return 1;
  }
  
  return 0;
}

// Traj_CharmmDcd::writeDcdHeader()
/** Write the charmm dcd header. File should already be open.  All integers 
  * will be written at default OS size no matter what. For now alway write 
  * little-endian as well.
  */
int Traj_CharmmDcd::writeDcdHeader(int nframes) {
  byte8 dcdkey;
  headerbyte buffer;
  // Write 84 - CORD + header size
  WriteBlock(84);
  // Write CORD/VELD header, 4 bytes only
  dcdkey.i[1] = 0;
  if (isVel_) {
    dcdkey.c[0]='V';
    dcdkey.c[1]='E';
    dcdkey.c[2]='L';
    dcdkey.c[3]='D';
  } else {
    dcdkey.c[0]='C';
    dcdkey.c[1]='O';
    dcdkey.c[2]='R';
    dcdkey.c[3]='D';
  }
  file_.Write(dcdkey.c, sizeof(unsigned char)*4);
  // Set up header information, 80 bytes
  memset(buffer.c, 0, 80*sizeof(unsigned char));
  // Frames
  //buffer.i[0] = trajParm->parmFrames;
  buffer.i[0] = nframes;
  // Starting timestep
  buffer.i[1] = initialStep_;
  // Number of steps between frames
  buffer.i[2] = stepsBetweenFrames_;
  // Total steps; calculate from nframes * stepsBetweenFrames_
  buffer.i[3] = nframes * stepsBetweenFrames_;
  //mprintf("DEBUG: Total dcd simulation steps = %i\n", buffer.i[3]);
  // For velocity traj only
  if (isVel_)
    buffer.i[4] = 1;
  // Number of fixed atoms
  buffer.i[8] = 0;
  // Timestep - convert from ps to AKMA
  buffer.f[9] = (float)(timeStep_ / CHARMMTIME_TO_PS_);
  // Default to SHAPE
  if (charmmCellType_ == UNKNOWN)
    charmmCellType_ = SHAPE;
  // Charmm version. Just set to 35 for now. If storing unit cell params
  // instead of shape matrix set version to 21.
  if (charmmCellType_ == CHARMM)
    buffer.i[19] = 21;
  else
    buffer.i[19] = 35;
  // Box information
  if (CoordInfo().HasBox()) {
    buffer.i[10] = 1;
    boxBytes_ = 48 + (2 * blockSize_);
  } else
    boxBytes_ = 0;
  // Write the header
  file_.Write(buffer.c, sizeof(unsigned char)*80);
  // Write endblock size
  WriteBlock(84);
  // Write title block - only 1 title for now
  // Title block size will be 4 + (NTITLE * 80)
  WriteBlock(84);
  // Write NTITLE
  dcdkey.i[0] = 1; 
  file_.Write(dcdkey.i, sizeof(int)*1);
  // If title is longer than 80 truncate it for now
  std::string title = Title();
  if (title.size() > 80)
    mprintf("Warning: CharmmDCD: Title size is > 80 chars, truncating to 80.\n");
  title.resize(80, ' ');
  // Write title
  file_.Write((char*)title.c_str(), 80*sizeof(char));
  // Write title end block
  WriteBlock(84);
  // Write atom block - 4 bytes
  WriteBlock(4);
  dcdkey.i[0] = dcdatom_;
  file_.Write(dcdkey.i, sizeof(int));
  WriteBlock(4);

  return 0;
}

// Traj_CharmmDcd::writeFrame()
int Traj_CharmmDcd::writeFrame(int set, Frame const& frameOut) {
  // Box coords - 6 doubles, 48 bytes
  if (boxBytes_ != 0) {
    double boxtmp[6];
    if (charmmCellType_ == SHAPE) {
      if (!frameOut.BoxCrd().Is_Symmetric())
        incrementSymmetricWarnCount(set, "Charmm DCD");
      //frameOut.BoxCrd().GetSymmetricShapeMatrix( boxtmp );
      Matrix_3x3 const& ucell = frameOut.BoxCrd().UnitCell();
      boxtmp[0] = ucell[0]; // XX
      boxtmp[1] = ucell[1]; // XY
      boxtmp[2] = ucell[4]; // YY
      boxtmp[3] = ucell[2]; // XZ
      boxtmp[4] = ucell[5]; // YZ
      boxtmp[5] = ucell[8]; // ZZ
    } else {
      if (!frameOut.BoxCrd().Is_X_Aligned())
        incrementXalignWarnCount(set, "Charmm DCD");
      if (charmmCellType_ == NAMD) {
        /* The format for the 'box' array used in cpptraj is not the same as the
         * one used for NAMD dcd files.  Refer to the reading routine above
         * for a description of the box info.
         */
        boxtmp[0] = frameOut.BoxCrd().Param(Box::X);
        boxtmp[2] = frameOut.BoxCrd().Param(Box::Y);
        boxtmp[5] = frameOut.BoxCrd().Param(Box::Z);
        // The angles must be reported in cos(angle) format
        // TODO set cos(90) to zero?
        boxtmp[1] = cos(frameOut.BoxCrd().Param(Box::GAMMA) * Constants::DEGRAD);
        boxtmp[3] = cos(frameOut.BoxCrd().Param(Box::BETA ) * Constants::DEGRAD);
        boxtmp[4] = cos(frameOut.BoxCrd().Param(Box::ALPHA) * Constants::DEGRAD);
      } else {
        // Native charmm mode
        boxtmp[0] = frameOut.BoxCrd().Param(Box::X);
        boxtmp[1] = frameOut.BoxCrd().Param(Box::Y);
        boxtmp[2] = frameOut.BoxCrd().Param(Box::Z);
        boxtmp[3] = frameOut.BoxCrd().Param(Box::ALPHA);
        boxtmp[4] = frameOut.BoxCrd().Param(Box::BETA);
        boxtmp[5] = frameOut.BoxCrd().Param(Box::GAMMA);
      }
    }
    WriteBlock(48);
    if (file_.Write(boxtmp, sizeof(double)*6)) {
      mprinterr("Error: Failed writing box for DCD trajectory frame %i\n", set+1);
      return 1;
    }
    WriteBlock(48);
  }
  // Put X coords into xyz arrays
  const double* XYZ;
  if (isVel_)
    XYZ = frameOut.vAddress();
  else
    XYZ = frameOut.xAddress();
  for (int i = 0; i < dcdatom_; i++) {
    xcoord_[i] = (float)*(XYZ++);
    ycoord_[i] = (float)*(XYZ++);
    zcoord_[i] = (float)*(XYZ++);
  }
  // Write x coords
  WriteBlock(coordinate_size_);
  if (file_.Write(xcoord_, coordinate_size_)) {
    mprinterr("Error: Failed writing X coordinates for DCD trajectory frame %i\n", set+1);
    return 1;
  }
  WriteBlock(coordinate_size_);
  // Write y coords
  WriteBlock(coordinate_size_);
  if (file_.Write(ycoord_, coordinate_size_)) {
    mprinterr("Error: Failed writing Y coordinates for DCD trajectory frame %i\n", set+1);
    return 1;
  }
  WriteBlock(coordinate_size_);
  // Write z coords 
  WriteBlock(coordinate_size_);
  if (file_.Write(zcoord_, coordinate_size_)) {
    mprinterr("Error: Failed writing Z coordinates for DCD trajectory frame %i\n", set+1);
    return 1;
  }
  WriteBlock(coordinate_size_);
  // Update frame count
  dcdframes_++;
  return 0;
}
 
// Traj_CharmmDcd::info()
void Traj_CharmmDcd::Info() {
  mprintf("is a CHARMM DCD file");
  if (isVel_)
    mprintf(" (velocities)");
  else
    mprintf(" (coords)");
  if (isBigEndian_)
    mprintf(" Big Endian");
  else
    mprintf(" Little Endian");
  if (is64bit_) 
    mprintf(" 64 bit");
  else 
    mprintf(" 32 bit");
}
#ifdef MPI
// =============================================================================
int Traj_CharmmDcd::parallelOpenTrajin(Parallel::Comm const& commIn) {
  mprinterr("Error: Parallel read not supported for Charmm DCD.\n");
  return 1;
}

/** This assumes file has been previously set up with parallelSetupTrajout
  * and header has been written, so open append.
  */
int Traj_CharmmDcd::parallelOpenTrajout(Parallel::Comm const& commIn) {
  return (file_.ParallelOpenFile( CpptrajFile::APPEND, commIn ));
}

/** First master performs all necessary setup, then sends info to all children.
  */
int Traj_CharmmDcd::parallelSetupTrajout(FileName const& fname, Topology* trajParm,
                                         CoordinateInfo const& cInfoIn,
                                         int NframesToWrite, bool append,
                                         Parallel::Comm const& commIn)
{
  int err = 0;
  // In parallel MUST know # of frames to write in order to correctly set size
  if (NframesToWrite < 1) {
    mprinterr("Error: # frames to write must be known for Charmm DCD output in parallel.\n");
    err = 1;
  } else if (commIn.Master()) {
    // NOTE: This writes the header.
    err = setupTrajout(fname, trajParm, cInfoIn, NframesToWrite, append);
    // Calculate number of free atoms (#total - #fixed) // TODO put in setupTrajout?
    nfreeat_ = dcdatom_ - nfixedat_;
    // Setup frame sizes // TODO put in setupTrajout?
    setFrameSizes();
    // Header size should be current position since header has just been written.
    headerBytes_ = (size_t)file_.Tell(); // TODO put in setupTrajout?
    // NOTE: setupTrajout leaves file open. Should this change?
    file_.CloseFile();
  }
  commIn.MasterBcast(&err, 1, MPI_INT);
  if (err != 0) return 1;
  // Broadcast info to non-master processes.
  BroadcastTrajIO( commIn );
  // TODO for simplicity converting everything to int. Should be double for larger #s?
  static const unsigned int BCAST_SIZE = 15;
  std::vector<int> buf( BCAST_SIZE );
  if (commIn.Master()) {
    master_ = true;
    buf[0]  = dcdatom_;
    buf[1]  = dcdframes_;
    buf[2]  = (int)isBigEndian_;
    buf[3]  = (int)is64bit_;
    buf[4]  = (int)isVel_;
    buf[5]  = (int)blockSize_;
    buf[6]  = (int)dcd_dim_;
    buf[7]  = (int)boxBytes_;
    buf[8]  = (int)frame1Bytes_;
    buf[9]  = (int)frameNBytes_;
    buf[10] = (int)headerBytes_;
    buf[11] = (int)coordinate_size_;
    buf[12] = nfixedat_;
    buf[13] = nfreeat_;
    buf[14] = (int)charmmCellType_;
    commIn.MasterBcast(&buf[0], buf.size(), MPI_INT);
    if (nfixedat_ != 0)
      commIn.MasterBcast(freeat_, nfreeat_, MPI_INT);
  } else {
    master_ = false;
    commIn.MasterBcast(&buf[0], buf.size(), MPI_INT);
    dcdatom_         = buf[0];
    dcdframes_       = buf[1];
    isBigEndian_     = (bool)buf[2];
    is64bit_         = (bool)buf[3];
    isVel_           = (bool)buf[4];
    blockSize_       = (size_t)buf[5];
    dcd_dim_         = (size_t)buf[6];
    boxBytes_        = (size_t)buf[7];
    frame1Bytes_     = (size_t)buf[8];
    frameNBytes_     = (size_t)buf[9];
    headerBytes_     = (size_t)buf[10];
    coordinate_size_ = (size_t)buf[11];
    nfixedat_        = buf[12];
    nfreeat_         = buf[13];
    charmmCellType_  = (CType)buf[14];
    if (nfixedat_ > 0) {
      freeat_ = new int[ nfreeat_ ];
      commIn.MasterBcast(freeat_, nfreeat_, MPI_INT);
    }
    if (append)
      file_.SetupAppend( fname, debug_ );
    else
      file_.SetupWrite( fname, debug_ );
    AllocateCoords();
  }
  if (debug_ > 0)
    rprintf("Charmm DCD: headerBytes_=%zu  frame1Bytes_=%zu  frameNBytes_=%zu\n",
            headerBytes_, frame1Bytes_, frameNBytes_);
  return 0;
}

int Traj_CharmmDcd::parallelReadFrame(int set, Frame& frameIn) { return 1; }

int Traj_CharmmDcd::parallelWriteFrame(int set, Frame const& frameOut) {
  // Seek to given frame.
  seekToFrame( set );
  return ( writeFrame(set, frameOut) );
}

void Traj_CharmmDcd::parallelCloseTraj() {
  byte8 framecount;
  if (file_.IsOpen() && file_.Access() != CpptrajFile::READ) {
    file_.CloseFile();
    framecount.i[1] = 0;
    framecount.i[0] = dcdframes_;
    if (debug_>0) mprintf("\tDEBUG: Parallel updated DCD frame count is %i\n", dcdframes_);
    if (master_) {
      file_.OpenFile(CpptrajFile::UPDATE);
      file_.Seek( blockSize_+4 );
      // NOTE: Here we are ensuring that ONLY 4 bytes are written. This could
      //       overflow for large # of frames.
      file_.Write(framecount.c,sizeof(unsigned char)*4);
    }
    file_.CloseFile();
  } else
    file_.CloseFile();
}
#endif
