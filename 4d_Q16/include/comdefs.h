// -----------------------------------------------------------------
// Macros and declarations for communications routines com_*.c
// Assume that the lattice is stored as an array of site structs

// For non-MPI ('vanilla') running,
// define static inline versions of the following functions:
// mynode()               Return node number of this node
// numnodes()             Return number of nodes
// g_sync()               Provide a synchronization point for all nodes
// g_intsum()             Sum an integer over all nodes
// g_uint32sum()          Sum an unsigned 32-bit integer over all nodes
// g_floatsum()           Sum a Real over all nodes
// g_vecfloatsum()        Sum a vector of Reals over all nodes
// g_doublesum()          Sum a double over all nodes
// g_vecdoublesum()       Sum a vector of doubles over all nodes
// g_complexsum()         Sum a generic precision complex number over all nodes
// g_veccomplexsum()      Sum a vector of generic precision complex numbers
//                          over all nodes
// g_dcomplexsum()        Sum a double precision complex number over all nodes
// g_vecdcomplexsum()     Sum a vector of double_complex over all nodes
// g_xor32()              Find global exclusive or of 32-bit word
// g_floatmax()           Find maximum Real over all nodes
// g_doublemax()          Find maximum double over all nodes
// broadcast_float()      Broadcast a Real from node 0 to all nodes
// broadcast_double()     Broadcast a double from node 0 to all nodes
// broadcast_complex()    Broadcast a generic precision complex number
// broadcast_dcomplex()   Broadcast a double precision complex number
// broadcast_bytes()      Broadcast a number of bytes
// prepare_gather()       Allocate buffers for a previously declared gather
//                          Will automatically be called from do_gather()
//                          if not done before
// do_gather()            Execute a previously declared gather
// wait_gather()          Wait for receives to finish,
//                          ensuring that the data have actually arrived,
//                          and set pointers to received data
// cleanup_gather()       Free all the buffers that were allocated
//                          NB: The gathered data may soon disappear
// cleanup_general_gather()
//                        Free all the buffers that were allocated
//                          NB: The gathered data may soon disappear
// -----------------------------------------------------------------



// -----------------------------------------------------------------
#ifndef _COMDEFS_H
#define _COMDEFS_H
#include "../include/int32type.h"
#include "../include/susy.h"
#include "../include/complex.h"

// Arguments to the make_gather() routine
#define FORWARDS         1
#define BACKWARDS      (-1)   // BACKWARDS = -FORWARDS
#define OWN_INVERSE      0
#define WANT_INVERSE     1
#define NO_INVERSE       2
#define ALLOW_EVEN_ODD   0
#define NO_EVEN_ODD      1
#define SAME_PARITY      0
#define SWITCH_PARITY    1
#define SCRAMBLE_PARITY  2

// msg_tag structure used for gathers
// Actual structure defined in individual com_*.c files
typedef struct msg_tag msg_tag;
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Declarations for all exported routines in the com_*.c files
void initialize_machine(int *argc, char ***argv);
void normal_exit(int status);
void terminate(int status);
char* machine_type(void);

#ifdef MPI
int mynode(void);
int numnodes(void);
#else
static inline int mynode(void) { return 0; }
static inline int numnodes(void) { return 1; }
#endif

#ifdef MPI
void g_sync(void);
void g_intsum(int *ipt);
void g_uint32sum(u_int32type *pt);
void g_floatsum(Real *fpt);
void g_vecfloatsum(Real *fpt, int nReals);
void g_doublesum(double *dpt);
void g_vecdoublesum(double *dpt, int ndoubles);
void g_complexsum(complex *cpt);
void g_veccomplexsum(complex *cpt, int ncomplex);
void g_dcomplexsum(double_complex *cpt);
void g_vecdcomplexsum(double_complex *cpt, int ncomplex);
void g_xor32(u_int32type *pt );
void g_floatmax(Real *fpt);
void g_doublemax(double *dpt);
void broadcast_float(Real *fpt);
void broadcast_double(double *dpt);
void broadcast_complex(complex *cpt);
void broadcast_dcomplex(double_complex *cpt);
void broadcast_bytes(char *buf, int size);
#else
static inline void g_sync(void) { };
static inline void g_intsum(int *ipt) { };
static inline void g_uint32sum(u_int32type *pt) { };
static inline void g_floatsum(Real *fpt) { };
static inline void g_vecfloatsum(Real *fpt, int nReals) { };
static inline void g_doublesum(double *dpt) { };
static inline void g_vecdoublesum(double *dpt, int ndoubles) { };
static inline void g_complexsum(complex *cpt) { };
static inline void g_veccomplexsum(complex *cpt, int ncomplex) { };
static inline void g_dcomplexsum(double_complex *cpt) { };
static inline void g_vecdcomplexsum(double_complex *cpt, int ncomplex) { };
static inline void g_xor32(u_int32type *pt ) { };
static inline void g_floatmax(Real *fpt) { };
static inline void g_doublemax(double *dpt) { };
static inline void broadcast_float(Real *fpt) { };
static inline void broadcast_double(double *dpt) { };
static inline void broadcast_complex(complex *cpt) { };
static inline void broadcast_dcomplex(double_complex *cpt) { };
static inline void broadcast_bytes(char *buf, size_t size) { };
#endif

void send_integer(int tonode, int *address);
void send_field(char *buf, int size, int tonode);
void receive_integer(int fromnode, int *address);
void get_field(char *buf, int size, int fromnode);

double dclock_cpu(void);
double dclock(void);
void time_stamp(const char *msg);

void make_nn_gathers(void);
void sort_eight_gathers(int index);
#define sort_eight_neighborlists sort_eight_gathers

int make_gather(
  void (*func)(int, int, int, int, int*, int, int*, int*, int*, int*),
            /* function which defines sites to gather from */
  int *args,    /* list of arguments, to be passed to function */
  int inverse,    /* OWN_INVERSE, WANT_INVERSE, or NO_INVERSE */
  int want_even_odd,  /* ALLOW_EVEN_ODD or NO_EVEN_ODD */
  int parity_conserve); /* {SAME,SWITCH,SCRAMBLE}_PARITY */

msg_tag* declare_gather_site(
  field_offset field, /* which field? Some member of structure "site" */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int parity,   /* parity of sites whose neighbors we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

#ifdef MPI
void prepare_gather(msg_tag *mbuf);
void do_gather(msg_tag *mbuf);
void wait_gather(msg_tag *mbuf);
void cleanup_gather(msg_tag *mbuf);
#else
static inline void prepare_gather(msg_tag *mbuf) { };
static inline void do_gather(msg_tag *mbuf) { };
static inline void wait_gather(msg_tag *mbuf) { };
static inline void cleanup_gather(msg_tag *mbuf) { };
#endif

msg_tag* start_gather_site(
  field_offset field, /* which field? Some member of structure "site" */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int parity,   /* parity of sites whose neighbors we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

msg_tag* declare_gather_field(
  void *field,   /* which field? pointer returned by malloc() */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int parity,   /* parity of sites whose neighbors we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

msg_tag* declare_strided_gather(
  void *field,          /* source buffer aligned to desired field */
  int stride,           /* bytes between fields in source buffer */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int subl,   /* subl of sites whose neighbors we gather.
         It is EVENANDODD, if all sublattices are done. */
  char **dest);  /* one of the vectors of pointers */

msg_tag* start_gather_field(
  void *field,   /* which field? pointer returned by malloc() */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int parity,   /* parity of sites whose neighbors we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

void accumulate_gather(
  msg_tag **mmtag,      /* msg_tag to accumulate into */
  msg_tag *mtag);       /* msg_tag to add to the gather */

void declare_accumulate_gather_site(
  msg_tag **mmtag,      /* msg_tag to accumulate into */
  field_offset field, /* which field? Some member of structure "site" */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int parity,   /* parity of sites whose neighbors we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

void declare_accumulate_gather_field(
  msg_tag **mmtag,      /* msg_tag to accumulate into */
  void *field,   /* which field? pointer returned by malloc() */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int index,    /* direction to gather from. eg XUP - index into
         neighbor tables */
  int parity,   /* parity of sites whose neighbors we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

msg_tag* start_general_gather_site(
  field_offset field, /* which field? Some member of structure "site" */
  int size,   /* size in bytes of the field (eg sizeof(vector))*/
  int *displacement,  /* displacement to gather from. four components */
  int parity,   /* parity of sites to which we gather.
         one of EVEN, ODD or EVENANDODD. */
  char **dest);  /* one of the vectors of pointers */

msg_tag* start_general_gather_field(
 void *field,          /* which field? Pointer returned by malloc() */
 int size,    /* size in bytes of the field (eg sizeof(vector))*/
 int *displacement, /* displacement to gather from. four components */
 int parity,    /* parity of sites to which we gather.
         one of EVEN, ODD or EVENANDODD. */
 char **dest);   /* one of the vectors of pointers */

void wait_general_gather(msg_tag *mbuf);
#ifdef MPI
void cleanup_general_gather(msg_tag *mbuf);
#else
static inline void cleanup_general_gather(msg_tag *mbuf) { };
#endif
#endif
// -----------------------------------------------------------------
