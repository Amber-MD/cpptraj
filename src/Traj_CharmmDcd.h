#ifndef INC_TRAJ_CHARMMDCD_H
#define INC_TRAJ_CHARMMDCD_H
#include "TrajectoryIO.h"
#include "CpptrajFile.h"
/// TrajectoryIO class for reading coordinates from charmm dcd files.
class Traj_CharmmDcd : public TrajectoryIO {
  public :
    Traj_CharmmDcd();
    static BaseIOtype* Alloc() { return (BaseIOtype*)new Traj_CharmmDcd(); }
    static void WriteHelp();
    static void ReadHelp();
    ~Traj_CharmmDcd();
  private:
    int dcdatom_;            ///< Number of atoms in DCD file.
    int dcdframes_;          ///< Number of frames in DCD file.
    bool isBigEndian_;       ///< True if file is Big endian
    bool is64bit_;           ///< True if file is 64 bit
    bool isVel_;             ///< True if this is a velocity trajectory
    unsigned int blockSize_; ///< Size of block bytes: 32 bit = 4, 64 bit = 8
    size_t dcd_dim_;         ///< Number of dimensions in DCD file.
    size_t boxBytes_;        ///< Number of bytes used by box coords if present.
    size_t frame1Bytes_;     ///< Number of bytes used by first frame.
    size_t frameNBytes_;     ///< Number of bytes used by other frames (==frame1 if namnf==0).
    size_t headerBytes_;     ///< Size of DCD header in bytes.
    size_t coordinate_size_; ///< Size of X|Y|Z coord frame in bytes.
    int nfixedat_;           ///< Number of fixed atoms
    int nfreeat_;            ///< Number of free atoms
    enum CType { UNKNOWN = 0, SHAPE, NAMD, CHARMM };
    CType charmmCellType_;   ///< If SHAPE (default), unit cell info is stored as shape matrix.
    int* freeat_;            ///< Free atom indices (start from 1)
    float* freexyz_;         ///< Hold X, Y, and Z coords of free atoms when there are fixed atoms
    float* xcoord_;          ///< Master coord array, start of X coords
    float* ycoord_;          ///< Pointer to start of Y coords in master coord array
    float* zcoord_;          ///< Pointer to start of Z coords in master coord array
    CpptrajFile file_;       ///< Input/Output file
    double timeStep_;        ///< Time step for writing
    int stepsBetweenFrames_; ///< # of steps between frames (write)
    int initialStep_;        ///< Initial step (write)
    int versionNumber_;      ///< Version number (read); used as a fallback to assign box type
    static const double CHARMMTIME_TO_PS_; ///< Used to convert to/from charmm AKMA time

    union headerbyte { unsigned char c[80]; int i[20]; float f[20]; };
    int ReadBlock(int);
    int WriteBlock(int);
    void AllocateCoords();
    int readDcdHeader();
    int setupBox(double*);
    int ReadBox(double*);
    int writeDcdHeader(int);
    inline void seekToFrame(int);
    int readCoords(float*, int);
    inline int readXYZ(int, double*);
    void setFrameSizes();

    // Inherited functions
    bool ID_TrajFormat(CpptrajFile&);
    int setupTrajin(FileName const&, Topology*);
    int setupTrajout(FileName const&, Topology*, CoordinateInfo const&,int, bool);
    int openTrajin();
    void closeTraj();
    int readFrame(int,Frame&);
    int readVelocity(int,Frame&);
    int writeFrame(int,Frame const&);
    void Info();
    int processReadArgs(ArgList&);
    int processWriteArgs(ArgList&, DataSetList const&);

    int readForce(int, Frame&)    { return 1; }
#   ifdef MPI
    // Parallel functions
    int parallelOpenTrajin(Parallel::Comm const&);
    int parallelOpenTrajout(Parallel::Comm const&);
    int parallelSetupTrajout(FileName const&, Topology*, CoordinateInfo const&,
                             int, bool, Parallel::Comm const&);
    int parallelReadFrame(int, Frame&);
    int parallelWriteFrame(int, Frame const&);
    void parallelCloseTraj();

    bool master_;
#   endif
};
#endif
