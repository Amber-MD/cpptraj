#include <cstdio>  // sscanf
#include <cstdlib> // atoi, atof
#include <cstring> // strncmp
#include <cctype>  // isalpha
#include <algorithm> // std::copy
#include "PDBfile.h"
#include "CpptrajStdio.h"
#include "Hybrid36.h"
#include "StringRoutines.h" // integerToString

// ----- SSBOND Class ---------------------------------------------------------- 
PDBfile::SSBOND::SSBOND() :
  idx1_(-1), idx2_(-1), rnum1_(-1), rnum2_(-1), 
  chain1_(' '), chain2_(' '), icode1_(' '), icode2_(' ')
{
  std::fill(name1_, name1_+4, '\0');
  std::fill(name2_, name1_+4, '\0');
}

/** CONSTRUCTOR - Take separate residue name and chain ID since things like
  *               the 'pdbv3' option can modify them for output.
  */
PDBfile::SSBOND::SSBOND(int idx1, int idx2,
                        std::string const& rname1, std::string const& cid1, Residue const& r1,
                        std::string const& rname2, std::string const& cid2, Residue const& r2) :
  idx1_(  idx1),                idx2_(  idx2),
  rnum1_( r1.OriginalResNum()), rnum2_( r2.OriginalResNum()),
  icode1_(r1.Icode()),          icode2_(r2.Icode())
{
  // TODO support >1 char chain ID?
  if (cid1.size() > 1)
    mprintf("Warning: Residue %i %s chain ID '%s' is too large for SSBOND - only using first char.\n", r1.OriginalResNum(), r1.c_str(), cid1.c_str());
  if (r2.ChainID().size() > 1)
    mprintf("Warning: Residue %i %s chain ID '%s' is too large for SSBOND - only using first char.\n", r2.OriginalResNum(), r2.c_str(), cid2.c_str());
  chain1_ = cid1[0];
  chain2_ = cid2[0];
  if (rname1.size() > 3)
    mprintf("Warning: Residue %i %s name is too large for SSBOND - only using first 3 chars.\n", r1.OriginalResNum(), rname1.c_str());
  if (rname2.size() > 3)
    mprintf("Warning: Residue %i %s name is too large for SSBOND - only using first 3 chars.\n", r2.OriginalResNum(), rname2.c_str());

  std::copy(rname1.c_str(), rname1.c_str()+3, name1_);
  name1_[3] = '\0';
  std::copy(rname2.c_str(), rname2.c_str()+3, name2_);
  name2_[3] = '\0';
}

/** COPY CONSTRUCTOR */
PDBfile::SSBOND::SSBOND(SSBOND const& rhs) :
  idx1_(  rhs.idx1_),   idx2_(  rhs.idx2_),
  rnum1_( rhs.rnum1_),  rnum2_( rhs.rnum2_),
  chain1_(rhs.chain1_), chain2_(rhs.chain2_),
  icode1_(rhs.icode1_), icode2_(rhs.icode2_)
{
  std::copy(rhs.name1_, rhs.name1_+4, name1_);
  std::copy(rhs.name2_, rhs.name2_+4, name2_);
}

/** ASSIGNMENT OPERATOR */
PDBfile::SSBOND& PDBfile::SSBOND::operator=(SSBOND const& rhs) {
  if (this != &rhs) {
    idx1_ = rhs.idx1_;
    idx2_ = rhs.idx2_;
    rnum1_ = rhs.rnum1_;
    rnum2_ = rhs.rnum2_;
    chain1_ = rhs.chain1_;
    chain2_ = rhs.chain2_;
    icode1_ = rhs.icode1_;
    icode2_ = rhs.icode2_;
    std::copy(rhs.name1_, rhs.name1_+3, name1_);
    std::copy(rhs.name2_, rhs.name2_+3, name2_);
  }
  return *this;
}

// ----- SymOp Class -----------------------------------------------------------
/** CONSTRUCTOR - no op. */
PDBfile::SymOp::SymOp() : idx_(1), ix_(5), iy_(5), iz_(5)
{}

/** CONSTRUCTOR - construct from NNNMMM character string. */
PDBfile::SymOp::SymOp(const char* ptr) : idx_(1), ix_(5), iy_(5), iz_(5)
{
  if (ptr == 0) return;
  if (ptr[0] == ' ' && ptr[1] == ' ' && ptr[2] == ' ' &&
      ptr[3] == ' ' && ptr[4] == ' ' && ptr[5] == ' ')
  {
    idx_ = 1;
    ix_ = 5;
    iy_ = 5;
    iz_ = 5;
    return;
  }
  // DO NNN
  char numstr[4];
  numstr[0] = ptr[0];
  numstr[1] = ptr[1];
  numstr[2] = ptr[2];
  numstr[3] = '\0';
  // TODO check for overflow? Shouldnt be possible with a 3 digit number
  idx_ = (Itype)atoi( numstr );
  // DO MMM
  numstr[1] = '\0';
  numstr[0] = ptr[3];
  ix_ = (Itype)atoi(numstr);
  numstr[0] = ptr[4];
  iy_ = (Itype)atoi(numstr);
  numstr[0] = ptr[5];
  iz_ = (Itype)atoi(numstr);
  //mprintf("DEBUG: idx= %hu  ix= %hu  iy= %hu  iz= %hu\n", idx_, ix_, iy_, iz_);
}

/** \return String containing NNNMMM code. */
std::string PDBfile::SymOp::OpString() const {
  std::string out;
  std::string nstr = integerToString( (int)idx_ );
  if (idx_ > 99)
    out.assign( nstr );
  else if (idx_ > 9)
    out = " " + nstr;
  else
    out = "  " + nstr;
  out.append( integerToString( ix_ ) );
  out.append( integerToString( iy_ ) );
  out.append( integerToString( iz_ ) );
  return out;
}

// ----- Link Class ------------------------------------------------------------
PDBfile::Link::Link() : rnum1_(-1), rnum2_(-1), altloc1_(' '), altloc2_(' '),
                        chain1_(' '), chain2_(' '), icode1_(' '), icode2_(' ')
{
  std::fill(aname1_, aname1_+5, '\0');
  std::fill(aname2_, aname2_+5, '\0');
  std::fill(rname1_, rname1_+4, '\0');
  std::fill(rname2_, rname2_+4, '\0');
}

PDBfile::Link::Link(const char* a1, char alt1, const char* r1, char ch1, int rnum1, char code1,
                    const char* a2, char alt2, const char* r2, char ch2, int rnum2, char code2,
                    SymOp const& S1, SymOp const& S2) :
  rnum1_(rnum1), rnum2_(rnum2), altloc1_(alt1), altloc2_(alt2), chain1_(ch1), chain2_(ch2), // FIXME support > 1 char chain ID?
  icode1_(code1), icode2_(code2), sym1_(S1), sym2_(S2)
{
  std::copy(a1, a1+4, aname1_); aname1_[4] = '\0'; 
  std::copy(a2, a2+4, aname2_); aname2_[4] = '\0'; 
  std::copy(r1, r1+3, rname1_); rname1_[3] = '\0'; 
  std::copy(r2, r2+3, rname2_); rname2_[3] = '\0';
} 

/** Link COPY CONSTRUCTOR */
PDBfile::Link::Link(Link const& rhs) : rnum1_(rhs.rnum1_), rnum2_(rhs.rnum2_),
                                       altloc1_(rhs.altloc1_), altloc2_(rhs.altloc2_),
                                       chain1_(rhs.chain1_), chain2_(rhs.chain2_),
                                       icode1_(rhs.icode1_), icode2_(rhs.icode2_),
                                       sym1_(rhs.sym1_), sym2_(rhs.sym2_)
{
  std::copy(rhs.aname1_, rhs.aname1_+5, aname1_);
  std::copy(rhs.aname2_, rhs.aname2_+5, aname2_);
  std::copy(rhs.rname1_, rhs.rname1_+4, rname1_);
  std::copy(rhs.rname2_, rhs.rname2_+4, rname2_);
}

/** Link ASSIGNMENT */
PDBfile::Link& PDBfile::Link::operator=(Link const& rhs) {
  if (this != &rhs) {
    rnum1_ = rhs.rnum1_;
    rnum2_ = rhs.rnum2_;
    altloc1_ = rhs.altloc1_;
    altloc2_ = rhs.altloc2_;
    chain1_ = rhs.chain1_;
    chain2_ = rhs.chain2_;
    icode1_ = rhs.icode1_;
    icode2_ = rhs.icode2_;
    sym1_   = rhs.sym1_;
    sym2_   = rhs.sym2_;
    std::copy(rhs.aname1_, rhs.aname1_+4, aname1_);
    std::copy(rhs.aname2_, rhs.aname2_+4, aname2_);
    std::copy(rhs.rname1_, rhs.rname1_+3, rname1_);
    std::copy(rhs.rname2_, rhs.rname2_+3, rname2_);
  }
  return *this;
}

// ===== PDBfile class =========================================================
/** PDB record types. NOTE: Must correspond with PDB_RECTYPE */
const char* PDBfile::PDB_RECNAME_[] = { 
  "ATOM  ", "HETATM", "CRYST1", "TER   ", "END   ", "ANISOU", "EndRec",
  "CONECT", "LINK  ", "REMARK", "REMARK", "REMARK", 0 };

/** Must correspond to NumWrapType */
const char* PDBfile::NumWrapTypeStr_[] = {
  "Reset to zero", ///< RESET
  "Hybrid36"       ///< HYBRID36
};

/** Corresponds to max int digit width plus null: -2147483647 */
const unsigned int PDBfile::MAX_DIGIT_ = 12;

/** CONSTRUCTOR */
PDBfile::PDBfile() :
  anum_(1),
  recType_(UNKNOWN),
  wrapType_(HYBRID36),
  lineLengthWarning_(false),
  coordOverflow_(false),
  useCol21_(false),
  has_large_chainid_(false)
{}

/** Set atom/residue number wrap type. Verbose, intended when setting up for writes. */
void PDBfile::SetWrapType(NumWrapType typeIn)
{
  wrapType_ = typeIn;
  mprintf("\tPDB atom/residue number out of range mode: %s\n", NumWrapTypeStr_[wrapType_]);
}

/** Set atom/residue number wrap type. Silent, intended when setting up for reads. */
void PDBfile::SetWrapTypeSilent(NumWrapType typeIn)
{
  wrapType_ = typeIn;
}

// PDBfile::IsPDBkeyword()
/** \return true if given string is a recognized PDB record keyword.
  * PDB record keywords are typically 6 characters long (including spaces),
  * so typically that is what CPPTRAJ looks for. However, in some cases
  * for various reasons CPPTRAJ will scan fewer characters (e.g. TER,
  * DBREF1, DBREF2, etc).
  */
bool PDBfile::IsPDBkeyword(std::string const& recname) {
  // Coordinate Section
  if (recname.compare(0,6,"MODEL ")==0) return true;
  if (recname.compare(0,6,"ATOM  ")==0) return true;
  if (recname.compare(0,6,"ANISOU")==0) return true;
  if (recname.compare(0,3,"TER"   )==0) return true; // To recognize blank TER cards.
  if (recname.compare(0,6,"HETATM")==0) return true;
  if (recname.compare(0,6,"ENDMDL")==0) return true;
  // Connectivity section
  if (recname.compare(0,6,"CONECT")==0) return true;
  // Title Section
  if (recname.compare(0,6,"HEADER")==0) return true;
  if (recname.compare(0,6,"SOURCE")==0) return true;
  if (recname.compare(0,6,"AUTHOR")==0) return true;
  if (recname.compare(0,6,"OBSLTE")==0) return true;
  if (recname.compare(0,6,"KEYWDS")==0) return true;
  if (recname.compare(0,6,"REVDAT")==0) return true;
  if (recname.compare(0,6,"TITLE ")==0) return true;
  if (recname.compare(0,6,"EXPDTA")==0) return true;
  if (recname.compare(0,6,"SPRSDE")==0) return true;
  if (recname.compare(0,6,"SPLT  ")==0) return true;
  if (recname.compare(0,6,"NUMMDL")==0) return true;
  if (recname.compare(0,6,"JRNL  ")==0) return true;
  if (recname.compare(0,6,"CAVEAT")==0) return true;
  if (recname.compare(0,6,"MDLTYP")==0) return true;
  if (recname.compare(0,6,"REMARK")==0) return true;
  if (recname.compare(0,6,"COMPND")==0) return true;
  // Primary Structure Section
  if (recname.compare(0,5,"DBREF" )==0) return true; // DBREF[|1|2]
  if (recname.compare(0,6,"SEQADV")==0) return true;
  if (recname.compare(0,6,"MODRES")==0) return true;
  if (recname.compare(0,6,"SEQRES")==0) return true;
  // Heterogen Section
  if (recname.compare(0,6,"HET   ")==0) return true;
  if (recname.compare(0,6,"HETNAM")==0) return true;
  if (recname.compare(0,6,"HETSYN")==0) return true;
  if (recname.compare(0,6,"FORMUL")==0) return true;
  // Secondary structure section
  if (recname.compare(0,6,"HELIX ")==0) return true;
  if (recname.compare(0,6,"SHEET ")==0) return true;
  // Connectivity Annotation section
  if (recname.compare(0,6,"SSBOND")==0) return true;
  if (recname.compare(0,6,"LINK  ")==0) return true;
  if (recname.compare(0,6,"CISPEP")==0) return true;
  // Miscellaneuous Features section
  if (recname.compare(0,6,"SITE  ")==0) return true;
  // Crystallographic and Coordinate Transformation Section 
  if (recname.compare(0,6,"CRYST1")==0) return true;
  if (recname.compare(0,5,"SCALE" )==0) return true; // SCALEn
  if (recname.compare(0,5,"ORIGX" )==0) return true; // ORIGXn
  if (recname.compare(0,5,"MTRIX" )==0) return true; // MTRIXn
  if (recname.compare(0,9,"USER  MOD")==0) return true; // reduce
  // Bookkeeping Section
  if (recname.compare(0,6,"MASTER")==0) return true;
  if (recname.compare(0,3,"END"   )==0) return true;
  return false;
}

// PDBfile::ID_PDB()
bool PDBfile::ID_PDB(CpptrajFile& fileIn) {
  // NOTE: ASSUME FILE SET UP FOR READ
  if (fileIn.OpenFile()) return false;
  std::string line1 = fileIn.GetLine();
  std::string line2 = fileIn.GetLine();
  fileIn.CloseFile();
  if (!IsPDBkeyword( line1 )) return false;
  if (!line2.empty() && !IsPDBkeyword( line2 )) return false;
  return true;
}

// PDBfile::NextRecord()
PDBfile::PDB_RECTYPE PDBfile::NextRecord() {
  if (NextLine() == 0) { // No more records to read
    recType_ = END_OF_FILE;
    return END_OF_FILE;
  }
  recType_ = UNKNOWN;
  // Try to ID the current record.
  if (strncmp(linebuffer_,"ATOM  ",6)==0 ||
      strncmp(linebuffer_,"HETATM",6)==0   )
    // Just return ATOM for ATOM/HETATM when reading.
    recType_ = ATOM;
  else if (strncmp(linebuffer_,"CONECT",6)==0)
    recType_ = CONECT;
  else if (strncmp(linebuffer_,"LINK  ",6)==0)
    recType_ = LINK;
  else if (strncmp(linebuffer_,"CRYST1",6)==0)
    recType_ = CRYST1;
  else if (linebuffer_[0]=='T' && linebuffer_[1]=='E' && linebuffer_[2]=='R')
    recType_ = TER;
  else if (linebuffer_[0]=='E' && linebuffer_[1]=='N' && linebuffer_[2]=='D')
    recType_ = END;
  else if (strncmp(linebuffer_,"REMARK",6)==0) {
    // REMARK record.
    //           111111111122222222
    // 0123456789012345678901234567
    // REMARK 465 MISSING  RESIDUES
    // REMARK 470 MISSING ATOM
    // REMARK 610 MISSING HETEROATOM
    if (linebuffer_[7] == '4' && linebuffer_[8] == '6' && linebuffer_[9] == '5')
      recType_ = MISSING_RES;
    else if (linebuffer_[7] == '4' && linebuffer_[8] == '7' && linebuffer_[9] == '0')
      recType_ = MISSING_ATOM;
    else if (linebuffer_[7] == '6' && linebuffer_[8] == '1' && linebuffer_[9] == '0')
      recType_ = MISSING_HET;
  }
  return recType_;
}

/** Get a residue from line with format:
  *           1111111111222222
  * 01234567890123456789012345
  * REMARK XXX   M RES C SSEQI
  */
Residue PDBfile::missing_res() const {
  // parse out res name
  std::string currentname;
  currentname.assign(linebuffer_+15, 3);
  // get chain
  char currentchain = linebuffer_[19];
  // get insertion code
  char currenticode = linebuffer_[26];
  // parse out res number
  std::string numbuf;
  numbuf.assign(linebuffer_+21, 5);
  //char numbuf[6];
  //std::copy(linebuffer_+21, linebuffer_+26, numbuf);
  //numbuf[5] = '\0';
  int currentres = atoi(numbuf.c_str());
  //mprintf("DEBUG: Missing residue %s %i icode= %c chain= %c\n",
  //        currentname.c_str(), currentres, currenticode, currentchain);
  return Residue(currentname, currentres, currenticode, std::string(1, currentchain));
}


/** Get a list of missing residues from the PDB file. */ // TODO record MODEL
int PDBfile::Get_Missing_Res(std::vector<Residue>& missingResidues) {
  bool inMissing = false;
  while (recType_ == MISSING_RES) {
    //mprintf("DEBUG: rectype=%i %s", (int)recType_, linebuffer_);
    if (!inMissing) {
      // Actual missing residues starts after:
      //           11111111112222222
      // 012345678901234567890123456
      // REMARK 465   M RES C SSSEQI
      if (linebuffer_[13] == 'M' && linebuffer_[15] == 'R' && linebuffer_[19] == 'C')
        inMissing = true;
    } else {
      missingResidues.push_back( missing_res() );
    }
    NextRecord();
    //mprintf("DEBUG: rectype=%i\n", (int)recType_);
  }
  return 0;
}

/** Get a list of residues missing heteroatoms */
int PDBfile::Get_Missing_Het(std::vector<Residue>& missingHet) {
  bool inMissing = false;
  while (recType_ == MISSING_HET) {
    //mprintf("DEBUG: rectype=%i %s", (int)recType_, linebuffer_);
    if (!inMissing) {
      // Actual missing residues starts after:
      //           11111111112222222
      // 012345678901234567890123456
      // REMARK 610   M RES C SSEQI
      if (linebuffer_[13] == 'M' && linebuffer_[15] == 'R' && linebuffer_[19] == 'C')
        inMissing = true;
    } else {
      missingHet.push_back( missing_res() );
    }
    NextRecord();
    //mprintf("DEBUG: rectype=%i\n", (int)recType_);
  }
  return 0;
}

/** \return Atom alt. loc. code from PDB ATOM/HETATM line. */
char PDBfile::pdb_AltLoc() const {
  return linebuffer_[16];
}

/** Decode atom number field. Automatically detect if hybrid36 encoding is present. */
int PDBfile::decodeAtomNum(const char* ptrIn)
{
  int ival = 0;
  bool isHy36 = false;
  const char* ptr = ptrIn;
  while (*ptr != '\0') {
    if (isalpha(*ptr)) {
      isHy36 = true;
      break;
    }
    ++ptr;
  }
  //mprintf("DEBUG: decodeAtomNum '%s' isHy36=%i", ptrIn, (int)isHy36);
  if (isHy36) {
    wrapType_ = HYBRID36;
    Cpptraj::Hybrid36::Decode(5, ptrIn, ival);
  } else
    ival = atoi(ptrIn);
  //mprintf("  ival=%i\n", ival); // DEBUG
  return ival;
}

/** \return Atom containing information from PDB ATOM/HETATM line. */
Atom PDBfile::pdb_Atom(char& altLoc, int& atnum) {
  // ATOM or HETATM keyword.
  // Check line length before any modification.
  size_t lineLength = strlen( linebuffer_ );
  // Atom number (6-11)
  altLoc = linebuffer_[11];
  linebuffer_[11] = '\0';
  //atnum = atoi(linebuffer_+6);
  atnum = decodeAtomNum(linebuffer_+6);
  linebuffer_[11] = altLoc;
  // Atom name (12-16), alt location indicator (16)
  // Replace asterisks in name with single quotes.
  altLoc = linebuffer_[16];
  linebuffer_[16] = '\0';
  NameType aname(linebuffer_+12);
  linebuffer_[16] = altLoc;
  // Element (76-77), Protect against broken PDB files (lines too short).
  char eltString[2]; eltString[0] = ' '; eltString[1] = ' ';
  if (lineLength > 77) {
    eltString[0] = linebuffer_[76];
    eltString[1] = linebuffer_[77];
  } else if (!lineLengthWarning_) {
    mprintf("Warning: PDB line length is short (%zu chars, expected 80).\n", lineLength);
    lineLengthWarning_ = true;
  }
  // NOTE: Additional values:
  //       10 chars between Bfactor and element: buffer[66] to buffer[75]
  //       Charge: buffer[78] and buffer[79]
  return Atom(aname, eltString);
}

/** Decode residue number field. Automatically detect if hybrid36 encoding is present. */
int PDBfile::decodeResNum(const char* ptrIn)
{
  int ival = 0;
  bool isHy36 = false;
  const char* ptr = ptrIn;
  while (*ptr != '\0') {
    if (isalpha(*ptr)) {
      isHy36 = true;
      break;
    }
    ++ptr;
  }
  if (isHy36) {
    wrapType_ = HYBRID36;
    Cpptraj::Hybrid36::Decode(4, ptrIn, ival);
  } else
    ival = atoi(ptrIn);
  return ival;
}

/** \return Residue containing residue info from ATOM/HETATM record. */
Residue PDBfile::pdb_Residue() {
  // Res name (17-20), Replace asterisks with single quotes.
  char savechar = linebuffer_[20];
  linebuffer_[20] = '\0';
  NameType resName(linebuffer_+17);
  linebuffer_[20] = savechar;
  // Chain ID (21) - extended is 20-21
  std::string chainID;
  if (linebuffer_[20] != ' ') {
    chainID.reserve(2);
    chainID += linebuffer_[20];
    has_large_chainid_ = true;
  } else
    chainID.reserve(1);
  chainID += linebuffer_[21];
  // Res num (22-26), insertion code (26)
  char icode = linebuffer_[26];
  linebuffer_[26] = '\0';
  //int resnum = atoi( linebuffer_+22 );
  int resnum = decodeResNum( linebuffer_+22 );
  linebuffer_[26] = icode;
  return Residue( resName, resnum, icode, chainID );
}

/** Print a warning if the large chain ID flag is set and reset the flag. */
void PDBfile::WarnLargeChainID() {
  if (has_large_chainid_) {
    mprintf("Warning: PDB file has large (>1 char) chain IDs.\n");
    has_large_chainid_ = false;
  }
}

// PDBfile::pdb_XYZ()
// NOTE: Should check for null Xout
void PDBfile::pdb_XYZ(double *Xout) {
  // X coord (30-38)
  char savechar = linebuffer_[38];
  linebuffer_[38] = '\0';
  Xout[0] = atof( linebuffer_+30 );
  linebuffer_[38] = savechar;
  // Y coord (38-46)
  savechar = linebuffer_[46];
  linebuffer_[46] = '\0';
  Xout[1] = atof( linebuffer_+38 );
  linebuffer_[46] = savechar;
  // Z coord (46-54)
  savechar = linebuffer_[54];
  linebuffer_[54] = '\0';
  Xout[2] = atof( linebuffer_+46 );
  linebuffer_[54] = savechar;
}

// PDBfile::pdb_OccupancyAndBfactor()
void PDBfile::pdb_OccupancyAndBfactor(float& occ, float& bfac) {
  // Occupancy (54-60)
  char savechar = linebuffer_[60];
  linebuffer_[60] = '\0';
  occ = atof(linebuffer_ + 54);
  linebuffer_[60] = savechar;
  // B-factor (60-66)
  savechar = linebuffer_[66];
  linebuffer_[66] = '\0';
  bfac = atof(linebuffer_ + 60);
  linebuffer_[66] = savechar;
}
  
/** Read charge and radius from PQR file (where occupancy and B-factor would be
  * in a PDB). Use sscanf() since these columns could have different widths.
  * Could fail if reading a PDB with values > 99.99 in B-factor column.
  */
void PDBfile::pdb_ChargeAndRadius(float& charge, float& radius) {
  sscanf(linebuffer_+54, "%f %f", &charge, &radius);
}

/** Set box[0-5] with A B C ALPHA BETA GAMMA from CRYST1 record. */
void PDBfile::readCRYST1(double* box) {
  // CRYST1 keyword. RECORD A B C ALPHA BETA GAMMA SGROUP Z
  unsigned int lb_size = strlen(linebuffer_);
  if (lb_size < 54) {
    mprintf("Warning: Malformed CRYST1 record. Skipping.\n");
    return;
  }
  // A=6-15 B=15-24 C=24-33
  unsigned int lb = 6;
  for (unsigned int ib = 0; ib != 3; ib++, lb += 9) {
    unsigned int end = lb + 9;
    char savechar = linebuffer_[end];
    linebuffer_[end] = '\0';
    box[ib] = atof( linebuffer_ + lb );
    linebuffer_[end] = savechar;
  }
  // alpha=33-40 beta=40-47 gamma=47-54
  for (unsigned int ib = 3; ib != 6; ib++, lb += 7) {
    unsigned int end = lb + 7;
    char savechar = linebuffer_[end];
    linebuffer_[end] = '\0';
    box[ib] = atof( linebuffer_ + lb );
    linebuffer_[end] = savechar;
  }
}

/** Print a warning to STDOUT if unit cell lengths are strange. */
static inline int box_warning(const double* box) {
  if (box[0] == 1.0 && box[1] == 1.0 && box[2] == 1.0) {
    mprintf("Warning: PDB cell lengths are all 1.0 Ang.;"
            " this usually indicates an invalid box.\n");
    return 1;
  }
  return 0;
}

/** Read box info from CRYST1, verbose.
  * \return 1 if box seems invalid.
  */
int PDBfile::pdb_Box_verbose(double* box) {
  readCRYST1(box);
  int isbadbox = box_warning(box);
  mprintf("\tRead CRYST1 info from PDB: a=%g b=%g c=%g alpha=%g beta=%g gamma=%g\n",
          box[0], box[1], box[2], box[3], box[4], box[5]);
  return isbadbox;
}

/** Read box info from CRYST1, warn only if box is strange looking.
  * \return 1 if box seems invalid.
  */
int PDBfile::pdb_Box_terse(double* box) {
  readCRYST1(box);
  return box_warning(box);
}

/** Read serial #s of atoms from a CONECT record. */
int PDBfile::pdb_Bonds(int* bnd) {
  unsigned int lb_size = strlen(linebuffer_);
  int Nscan = 0;
  for (unsigned int lb = 6; lb < lb_size; lb += 5) {
    // Check if first char is newline or final char is blank.
    if (linebuffer_[lb] == '\n' || linebuffer_[lb + 4] == ' ') break;
    // Safety valve
    if (Nscan == 5) {
      mprintf("Warning: CONECT record has more than 4 bonds. Only using first 4 bonds.\n");
      break;
    }
    unsigned int end = lb + 5;
    char savechar = linebuffer_[end];
    linebuffer_[end] = '\0';
    //bnd[Nscan++] = atoi( linebuffer_ + lb );
    bnd[Nscan++] = decodeAtomNum( linebuffer_ + lb );
    linebuffer_[end] = savechar;
  }
  if (Nscan < 2)
    mprintf("Warning: Malformed CONECT record: %s", linebuffer_);
  //mprintf("DEBUG: CONECT: Atom record %i to", bnd[0]);
  //for (int i = 1; i < Nscan; i++)
  //  mprintf(" %i", bnd[i]);
  //mprintf("\n");
  return Nscan;
}

/// Set with default no sym op link string
static inline void NoSymOp(char* ptr) {
  ptr[0] = ' ';
  ptr[1] = ' ';
  ptr[2] = '1';
  ptr[3] = '5';
  ptr[4] = '5';
  ptr[5] = '5';
  ptr[6] = '\0';
}

/** \return PDB LINK record. */
PDBfile::Link PDBfile::pdb_Link() {
//         1         2         3         4         5         6         7         8
//12345678901234567890123456789012345678901234567890123456789012345678901234567890
//LINK         O   GLY A  49                NA    NA A6001     1555   1555  2.98  
  // NOTE: ignoring symops and distance here.
  // Make 56 chars the minimum length for an acceptable LINK record
  // since this includes 2nd res sequence.
  unsigned int lb_size = strlen(linebuffer_);
  if (lb_size < 57) {
    mprintf("Warning: Malformed LINK record: %s", linebuffer_);
    return Link();
  } else if (lb_size < 80) {
    // For short records, make sure 2nd icode is not a newline
    if (linebuffer_[56] == '\n' || linebuffer_[56] == '\r')
      lb_size = 56;
  }
  char a1[4], a2[4], r1[3], r2[3], alt1, alt2, ch1, ch2, code1, code2;
  char sym1[7], sym2[7];
  NoSymOp( sym1 );
  NoSymOp( sym2 );
  int rnum1, rnum2;
  // Site 1
  std::copy(linebuffer_+12, linebuffer_+16, a1);
  alt1 = linebuffer_[16];
  std::copy(linebuffer_+17, linebuffer_+20, r1);
  ch1 = linebuffer_[21];
  code1 = linebuffer_[26];
  // Site 2
  std::copy(linebuffer_+42, linebuffer_+46, a2);
  alt2 = linebuffer_[46];
  std::copy(linebuffer_+47, linebuffer_+50, r2);
  ch2 = linebuffer_[51];
  if (lb_size > 56) {
    code2 = linebuffer_[56];
    // Symmetry ops
    std::copy(linebuffer_+59, linebuffer_+65, sym1);
    std::copy(linebuffer_+66, linebuffer_+72, sym2);
    //mprintf("DEBUG: Sym1: %s  Sym2: %s\n", sym1, sym2);
  } else
    code2 = ' ';
  // Residue numbers TODO restore nulled chars?
  linebuffer_[26] = '\0';
  //rnum1 = atoi(linebuffer_+22);
  rnum1 = decodeResNum(linebuffer_+22);
  linebuffer_[56] = '\0';
  //rnum2 = atoi(linebuffer_+52);
  rnum2 = decodeResNum(linebuffer_+52);
/*
  NOTE: sscanf may not reliable when width absolutely matters.
  int nscan = sscanf(linebuffer_+12, "%4s%c%3s%c%4i%c%4s%c%3s%c%4i%c",
                                  a1, &alt1, r1, &ch1, &rnum1, &code1,
                                  a2, &alt2, r2, &ch2, &rnum2, &code2);
  if (nscan < 12) {
    //mprintf("Warning: Malformed LINK record: %s", linebuffer_);
    mprintf("DEBUG:  a1=%c%c%c%c\n", a1[0], a1[1], a1[2], a1[3]);
    mprintf("DEBUG:  alt1=%c\n", alt1);
    mprintf("DEBUG:  r1=%c%c%c\n", r1[0], r1[1], r1[2]);
    mprintf("DEBUG:  ch1=%c\n", ch1);
    mprintf("DEBUG:  rnum1=%i\n", rnum1);
    mprintf("DEBUG:  code1=%c\n", code1);
  }
*/
  return Link( a1, alt1, r1, ch1, rnum1, code1,
               a2, alt2, r2, ch2, rnum2, code2,
               SymOp(sym1), SymOp(sym2) );
}

// -----------------------------------------------------------------------------
// PDBfile::WriteRecordHeader()
void PDBfile::WriteRecordHeader(PDB_RECTYPE Record, int anum, NameType const& name,
                                char altLoc, NameType const& resnameIn, std::string const& chain, 
                                int resnum, char icode, const char* Elt)
{
  char resName[7], atomName[5];
  char resNum[5], atomNum[6];

  resName[6]='\0';
  atomName[4]='\0';
  // Residue number in PDB format can only be 4 digits wide
  // Atom number in PDB format can only be 5 digits wide
  resNum[4]='\0';
  atomNum[5]='\0';
  if (wrapType_ == RESET) {
    // Reset the residue/atom numbering if out of range
    if (resnum > 9999)
      resnum = resnum % 10000;
    else if (resnum < -999)
      resnum = resnum % -1000;
    snprintf(resNum, 5, "%4i", resnum);
    if (anum > 99999)
      anum = anum % 100000;
    else if (anum < -9999)
      anum = anum % -10000;
    snprintf(atomNum, 6, "%5i", anum);
  } else {
    // Hybrid36 numbering
    Cpptraj::Hybrid36::Encode(4, resnum, resNum);
    Cpptraj::Hybrid36::Encode(5, anum, atomNum);
  }
  // Residue names in PDB format are 3 chars long, right-justified, starting
  // at column 18, while the alternate location indicator is column 17.
  // In theory, 4 character residue names are not supported. In practice, there
  // are two ways to do this. One is to hijack the alternate location 
  // indicator. The other is to make use of column 21. Neither way is strictly
  // PDB format compliant.
  resName[0] = altLoc;
  resName[1] = ' ';
  resName[2] = ' '; // NOTE location 3 is always set
  resName[4] = ' ';
  int rn_size = resnameIn.len();
  // Protect against residue names larger than 4 chars.
  if (rn_size > 4) {
    rn_size = 4;
    mprintf("Warning: Residue name '%s' is larger than 4 chars and will be truncated.\n",
            *resnameIn);
  }
  int rn_idx;
  if (rn_size == 4 && useCol21_)
    rn_idx = 4;
  else
    rn_idx = 3;
  for (int i = rn_size - 1; i > -1; i--, rn_idx--)
    resName[rn_idx] = resnameIn[i];
  // Chain ID
  // The chain ID normally is a single character in column 22.
  // We can support chain IDs of 2 characters (for e.g. hybrid36 PDBs)
  // by making use of column 21 as well, even though this is not
  // PDB-format compliant.
  resName[5] = ' ';
  if (!chain.empty()) {
    if (chain.size() == 1)
      resName[5] = chain[0];
    else if (!useCol21_) {
      resName[4] = chain[0];
      resName[5] = chain[1];
      has_large_chainid_ = true;
    }
  }
  // Determine size in characters of element name if given.
  int eNameChars = 0;
  if (Elt != 0) eNameChars = strlen( Elt );
  // For atoms with element names of 1 character, names in PDB format start
  // from col 14 when <= 3 chars, 13 when 4 chars. Atoms with element names of
  // 2 characters start from col 13.
  atomName[0] = ' ';
  atomName[1] = ' ';
  atomName[2] = ' ';
  atomName[3] = ' ';
  int an_size = name.len();
  // Protect against residue names larger than 4 chars.
  if (an_size > 4) {
    an_size = 4;
    mprintf("Warning: Atom name '%s' is larger than 4 chars and will be truncated.\n",
            *name);
  }
  if (eNameChars == 2 || an_size == 4) {
    // 4 chars or 2 char elt name
    for (int i = 0; i < an_size; i++)
      atomName[i] = name[i];
  } else {
    // <= 3 chars or 1 char elt name
    for (int i = 0; i < an_size; i++)
      atomName[i+1] = name[i];
  }
  // TODO if REMARK, which #?
  Printf("%-6s%5s %-4s%6s%4s%c",PDB_RECNAME_[Record], atomNum, atomName,
               resName, resNum, icode);
  if (Record == TER) Printf("\n");
}

// PDBfile::WriteHET()
void PDBfile::WriteHET(int res, double x, double y, double z) {
  WriteCoord(HETATM, anum_++, "XX", ' ', "XXX", "", 
             res, ' ', x, y, z, 0.0, 0.0, "", 0, false);
}

// PDBfile::WriteATOM()
void PDBfile::WriteATOM(int res, double x, double y, double z, 
                        const char* resnameIn, double Occ)
{
  WriteCoord(ATOM, anum_++, "XX", ' ', resnameIn, "",
             res, ' ', x, y, z, (float)Occ, 0.0, "", 0, false);
}

// PDBfile::WriteATOM()
void PDBfile::WriteATOM(const char* anameIn, int res, double x, double y, double z, 
                        const char* resnameIn, double Occ)
{
  WriteCoord(ATOM, anum_++, anameIn, ' ', resnameIn, "",
             res, ' ', x, y, z, (float)Occ, 0.0, "", 0, false);
}

// PDBfile::WriteCoord()
void PDBfile::WriteCoord(PDB_RECTYPE Record, int anum, NameType const& name,
                         NameType const& resnameIn, std::string const& chain, int resnum,
                         double X, double Y, double Z)
{
  WriteCoord(Record, anum, name, ' ', resnameIn, chain, 
             resnum, ' ', X, Y, Z, 0.0, 0.0, "", 0, false);
}

void PDBfile::WriteCoord(PDB_RECTYPE Record, int anum, NameType const& aname,
                         NameType const& rname, int resnum,
                         double X, double Y, double Z,
                         float Occ, float Bfac, const char* Elt, int charge)
{
  WriteCoord(Record, anum, aname, ' ', rname, "", resnum, ' ', X, Y, Z, 
             Occ, Bfac, Elt, charge, false);
}

/// Fill buffer with coordinates. If too large/small, fill with asterisks.
static inline void x_to_buf(char* coord_buf, double X, bool& coordOverflow)
{
  if (X > 9999.999 || X < -999.999) {
    coordOverflow = true;
    sprintf(coord_buf, "%8s", "********");
  } else
    sprintf(coord_buf, "%8.3f", X);
}

static inline void SetChargeString(char* charge_buf, int charge) {
  charge_buf[0] = ' ';
  charge_buf[1] = ' ';
  charge_buf[2] = '\0';
  if (charge > 0) {
    if (charge > 9) {
      mprintf("Warning: Charge %i is too large. Not printing.\n", charge);
    } else {
      charge_buf[0] = (char)(charge + '0');
      charge_buf[1] = '+';
    }
  } else if (charge < 0) {
    if (charge < -9) {
      mprintf("Warning: Charge %i is too large. Not printing.\n", charge);
    } else {
      charge = -charge;
      charge_buf[0] = (char)(charge + '0');
      charge_buf[1] = '-';
    }
  }
}

// PDBfile::WriteCoord()
void PDBfile::WriteCoord(PDB_RECTYPE Record, int anum, NameType const& name,
                         char altLoc,
                         NameType const& resnameIn, std::string const& chain, int resnum,
                         char icode,
                         double X, double Y, double Z, float Occ, float B, 
                         const char* Elt, int charge, bool highPrecision) 
{
  static char coord_buf[25];
  coord_buf[24] = '\0';
  // Write coordinates to buffer, detect overflow
  x_to_buf(coord_buf   , X, coordOverflow_);
  x_to_buf(coord_buf+8 , Y, coordOverflow_);
  x_to_buf(coord_buf+16, Z, coordOverflow_);
  WriteRecordHeader(Record, anum, name, altLoc, resnameIn,  chain, resnum, icode, Elt);
  static char charge_buf[3];
  SetChargeString(charge_buf, charge);
  if (highPrecision)
    Printf("   %24s%8.4f%8.4f      %2s%2s\n", coord_buf, Occ, B, Elt, charge_buf);
  else
    Printf("   %24s%6.2f%6.2f          %2s%2s\n", coord_buf, Occ, B, Elt, charge_buf);
}

// PDBfile::WriteANISOU()
void PDBfile::WriteANISOU(int anum, NameType const& name, 
                          NameType const& resnameIn, std::string const& chain, int resnum,
                          const double* anisou,
                          const char* Elt, int charge)
{ // TODO icode, altLoc
  // Convert to integers
  int u11 = (int)(anisou[0] * 10000);
  int u22 = (int)(anisou[1] * 10000);
  int u33 = (int)(anisou[2] * 10000);
  int u12 = (int)(anisou[3] * 10000);
  int u13 = (int)(anisou[4] * 10000);
  int u23 = (int)(anisou[5] * 10000);
  static char charge_buf[3];
  SetChargeString(charge_buf, charge);
  WriteRecordHeader(ANISOU, anum, name, ' ', resnameIn, chain, resnum, ' ', Elt);
  Printf(" %7i%7i%7i%7i%7i%7i      %2s%2s\n", u11, u22, u33,
         u12, u13, u23, Elt, charge_buf);
}

// PDBfile::WriteTITLE()
void PDBfile::WriteTITLE(std::string const& titleIn) {
  std::string titleOut;
  titleOut.reserve(70);
  int lineNum = 1;
  for (std::string::const_iterator t = titleIn.begin(); t != titleIn.end(); ++t) {
    if (titleOut.empty()) { // Start of a new line
      if (lineNum > 1) // Need to write continuation
        Printf("TITLE   %2i ", lineNum);
      else
        Printf("TITLE      ");
    }
    titleOut.push_back( *t );
    if (titleOut.size() == 69) {
      // Flush line
      Printf("%-69s\n", titleOut.c_str());
      lineNum++;
      titleOut.clear();
    }
  }
  // Flush any unwritten chars.
  if (!titleOut.empty())
    Printf("%-69s\n", titleOut.c_str());
}

/** Expect x, y, z, alpha, beta, gamma */
void PDBfile::WriteCRYST1(const double* box, const char* space_group) {
  if (box==0) return;
  // RECORD A B C ALPHA BETA GAMMA SGROUP Z
  Printf("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s%4i\n",
         box[0], box[1], box[2], box[3], box[4], box[5], space_group, 1);
}

/** Write MODEL record: 1-6 MODEL, 11-14 model serial # */
void PDBfile::WriteMODEL(int model) {
  // Since num frames could be large, do not format the integer with width - OK?
  Printf("MODEL     %i\n", model);
}

/** Wrap atom number. */
void PDBfile::atomNumber(int anum, char* atomNum)
const
{
  //if (wrapType_ == RESET) {
  //  // Reset the atom numbering if out of range
  //  if (anum > 99999)
  //    anum = anum % 100000;
  //  else if (anum < -9999)
  //    anum = anum % -10000;
  //  snprintf(atomNum, 6, "%5i", anum);
  //} else {
  if (wrapType_ == HYBRID36) {
    // Hybrid36 numbering
    Cpptraj::Hybrid36::Encode(5, anum, atomNum);
  } else {
    // For backwards compat, allow overflow
    snprintf(atomNum, MAX_DIGIT_, "%5i", anum);
  }
}

/** Write CONECT record: 1-6 CONECT, 7-11 serial #, 12-16 serial # ... */
void PDBfile::WriteCONECT(int atnum, std::vector<int> const& atrec, Atom const& atomIn) {
  if (atomIn.Nbonds() < 1) return;
  // Atom number in PDB format can only be 5 digits wide
  char atomNum[MAX_DIGIT_];
  atomNum[5]='\0';
  // PDB V3.3 spec: target-atom serial #s carried on these records also occur in increasing order.
  Atom atom(atomIn);
  atom.SortBonds();
  int nbond = 0;
  while (nbond < atom.Nbonds()) {
    if ((nbond % 4) == 0) {
      atomNumber(atnum, atomNum);
      Printf("CONECT%5s", atomNum);
    }
    atomNumber( atrec[atom.Bond(nbond++)], atomNum );
    Printf("%5s", atomNum);
    if ((nbond % 4) == 0 || nbond == atom.Nbonds())
      Printf("\n");
  }
}

/** This version is primarily intended for writing CONECT for disulfides. */
void PDBfile::WriteCONECT(int atnum1, int atnum2) {
  char atomNum1[6];
  atomNum1[5]='\0';
  char atomNum2[6];
  atomNum2[5]='\0';
  atomNumber(atnum1, atomNum1);
  atomNumber(atnum2, atomNum2);
  Printf("CONECT%5s%5s\n", atomNum1, atomNum2);
}

/** Wrap residue number */
void PDBfile::resNumber(int resnum, char* resNum)
const
{
//  if (wrapType_ == RESET) {
//    // Reset the residue/atom numbering if out of range
//    if (resnum > 9999)
//      resnum = resnum % 10000;
//    else if (resnum < -999)
//      resnum = resnum % -1000;
//    snprintf(resNum, 5, "%4i", resnum);
//  } else {
  if (wrapType_ == HYBRID36) {
    // Hybrid36 numbering
    Cpptraj::Hybrid36::Encode(4, resnum, resNum);
  } else {
    // For backwards compat, allow overflow
    snprintf(resNum, MAX_DIGIT_, "%4i", resnum);
  }
}

void PDBfile::WriteSSBOND(int num, SSBOND const& ss, float distIn) {
  // TODO: SymOp
  char resNum1[5];
  resNum1[4] = '\0';
  char resNum2[5];
  resNum2[3] = '\0';
  resNumber(ss.Rnum1(), resNum1);
  resNumber(ss.Rnum2(), resNum2);
  //Printf("SSBOND %3i %3s %c %4i%c   %3s %c %4i%c                       %6i %6i %5.2f\n", num,
  Printf("SSBOND %3i %3s %c %4s%c   %3s %c %4s%c                       %6s %6s %5.2f\n",
         num,
         ss.name1(), ss.Chain1(), resNum1, ss.Icode1(),
         ss.name2(), ss.Chain2(), resNum2, ss.Icode2(), "", "", distIn);
}

void PDBfile::WriteENDMDL() { Printf("ENDMDL\n"); }

void PDBfile::WriteEND()    { Printf("END   \n"); }

