#ifndef __GRAVITY_H__
#define __GRAVITY_H__

#include "TreeNode.h"
#include "GenericTreeNode.h"
#include "Space.h"
#include <experimental/simd>
#include <vector>
#include <cstdlib>
#include <type_traits>
#ifdef _MSC_VER
#include <malloc.h>
#else
#include <alloca.h>
#endif

extern cosmoType theta;
extern cosmoType thetaMono;

// Native SIMD layer on std::experimental::simd. Lane count comes from the
// target ABI (see configure.ac --enable-arch); no intrinsics are used.
using SSEcosmoType = std::experimental::native_simd<cosmoType>;
using SSEMask = std::experimental::native_simd_mask<cosmoType>;
#define SSE_VECTOR_WIDTH ((int)SSEcosmoType::size())

inline SSEcosmoType sseLoad(const cosmoType *p) {
  SSEcosmoType v;
  v.copy_from(p, std::experimental::element_aligned);
  return v;
}
inline void sseStore(cosmoType *p, SSEcosmoType v) {
  v.copy_to(p, std::experimental::element_aligned);
}
inline SSEcosmoType sseSelect(SSEMask m, SSEcosmoType t, SSEcosmoType f) {
  SSEcosmoType r = f;
  std::experimental::where(m, r) = t;
  return r;
}
// Masked-off lanes are zeroed even when x holds inf/NaN.
inline SSEcosmoType sseAnd(SSEMask m, SSEcosmoType x) {
  SSEcosmoType r(cosmoType(0));
  std::experimental::where(m, r) = x;
  return r;
}
inline bool sseNone(SSEMask m) {
  return !std::experimental::any_of(m);
}
inline SSEcosmoType sseMax(SSEcosmoType a, SSEcosmoType b) {
  return sseSelect(a > b, a, b);
}

#ifdef HEXADECAPOLE
// Component form of momEvalFmomrcm for the SIMD path, with the same operation
// order so results stay bit-identical. Node moments are scalars; each lane
// carries one particle.
inline void momEvalFmomrcmNative(const FMOMR *m, SSEcosmoType u, SSEcosmoType dir,
				 SSEcosmoType rx, SSEcosmoType ry, SSEcosmoType rz,
				 SSEcosmoType *fPot,
				 SSEcosmoType *axp, SSEcosmoType *ayp, SSEcosmoType *azp,
				 SSEcosmoType *magai) {
  // 1.0f/3.0f (float precision) is kept on purpose: master's SSE path
  // uses the same constant, so changing it breaks bit-exactness.
  const SSEcosmoType onethird = 1.0f/3.0f;
  SSEcosmoType xx,xy,xz,yy,yz,zz;
  SSEcosmoType xxx,xxy,xxz,xyy,yyy,yyz,xyz;
  SSEcosmoType g0,g2,g3,g4;

  u *= dir;
  g0 = dir;
  g2 = 3*dir*u*u;
  g3 = 5*g2*u;
  g4 = 7*g3*u;
  SSEcosmoType x = rx*dir, y = ry*dir, z = rz*dir;
  xx = COSMO_CONST(0.5)*x*x;
  xy = x*y;
  xz = x*z;
  yy = COSMO_CONST(0.5)*y*y;
  yz = y*z;
  zz = COSMO_CONST(0.5)*z*z;
  xxx = x*(onethird*xx - zz);
  xxz = z*(xx - onethird*zz);
  yyy = y*(onethird*yy - zz);
  yyz = z*(yy - onethird*zz);
  xx -= zz;
  yy -= zz;
  xxy = y*xx;
  xyy = x*yy;
  xyz = xy*z;

  // momFloat members are converted to the SIMD type before use, as in
  // momEvalMomr. A double * native_simd<float> product has no operator.
  auto mf = [](momFloat v) {
    return SSEcosmoType(static_cast<cosmoType>(v));
  };
  SSEcosmoType tx = g4*(mf(m->xxxx)*xxx + mf(m->xyyy)*yyy + mf(m->xxxy)*xxy
			+ mf(m->xxxz)*xxz + mf(m->xxyy)*xyy + mf(m->xxyz)*xyz
			+ mf(m->xyyz)*yyz);
  SSEcosmoType ty = g4*(mf(m->xyyy)*xyy + mf(m->xxxy)*xxx + mf(m->yyyy)*yyy
			+ mf(m->yyyz)*yyz + mf(m->xxyy)*xxy + mf(m->xxyz)*xxz
			+ mf(m->xyyz)*xyz);
  SSEcosmoType tz = g4*(-mf(m->xxxx)*xxz - mf(m->xyyy + m->xxxy)*xyz
			- mf(m->yyyy)*yyz + mf(m->xxxz)*xxx + mf(m->yyyz)*yyy
			- mf(m->xxyy)*(xxz + yyz) + mf(m->xxyz)*xxy
			+ mf(m->xyyz)*xyy);
  g4 = COSMO_CONST(0.25)*(tx*x + ty*y + tz*z);
  SSEcosmoType cx = g3*(mf(m->xxx)*xx + mf(m->xyy)*yy + mf(m->xxy)*xy
			+ mf(m->xxz)*xz + mf(m->xyz)*yz);
  SSEcosmoType cy = g3*(mf(m->xyy)*xy + mf(m->xxy)*xx + mf(m->yyy)*yy
			+ mf(m->yyz)*yz + mf(m->xyz)*xz);
  SSEcosmoType cz = g3*(-mf(m->xxx + m->xyy)*xz - mf(m->xxy + m->yyy)*yz
			+ mf(m->xxz)*xx + mf(m->yyz)*yy + mf(m->xyz)*xy);
  g3 = onethird*(cx*x + cy*y + cz*z);
  SSEcosmoType vx = g2*(mf(m->xx)*x + mf(m->xy)*y + mf(m->xz)*z);
  SSEcosmoType vy = g2*(mf(m->yy)*y + mf(m->xy)*x + mf(m->yz)*z);
  SSEcosmoType vz = g2*(-mf(m->xx + m->yy)*z + mf(m->xz)*x + mf(m->yz)*y);
  g2 = COSMO_CONST(0.5)*(vx*x + vy*y + vz*z);
  g0 *= mf(m->m);
  *fPot += -(g0 + g2 + g3 + g4);
  g0 += 5*g2 + 7*g3 + 9*g4;
  *axp += (vx + cx + tx - x*g0) * dir;
  *ayp += (vy + cy + ty - y*g0) * dir;
  *azp += (vz + cz + tz - z*g0) * dir;
  *magai = g0*dir;
}
#endif

/// A queued node contribution for a staged bucket. Moments are copied by value
/// so the queue does not depend on the tree node's lifetime.
struct BucketNodeTerm {
  MultipoleMoments m;
  Vector3D<cosmoType> cm;
};

/// A source particle queued for the same batched kernel as nodes.
/// base is the raw source position; off is the periodic offset, applied as
/// -packedPos + off + base to match master's SIMD operand order.
struct BucketPartTerm {
  Vector3D<cosmoType> off;
  Vector3D<cosmoType> base;
  cosmoType mass;
  cosmoType soft;
};

/// Queued terms per flush. Scales with the compile-time SIMD width.
/// The fork has no explicit batching. CHANGA_TERM_BATCH_MULT may be
/// overridden at build time to tune the batch size. The default of 8 gives
/// 16 terms per flush for SSE double and 32 for SSE float/AVX double.
#ifndef CHANGA_TERM_BATCH_MULT
#define CHANGA_TERM_BATCH_MULT 8
#endif
enum { TERM_BATCH_MAX = CHANGA_TERM_BATCH_MULT * SSE_VECTOR_WIDTH };

/// SIMD vectors per term pass in termBatchSoA. Term broadcasts and the
/// sseNone test are shared across these vectors. configure sets
/// CHANGA_SIMD_BLOCK_MULT (a power of two) for the target width.
#ifndef CHANGA_SIMD_BLOCK_MULT
#define CHANGA_SIMD_BLOCK_MULT 8
#endif
/// Stack budget in bytes for termBatchSoA's 10 block-sized arrays, about one
/// L1 data cache. configure passes the same value.
#ifndef CHANGA_SIMD_BLOCK_BUDGET
#error "CHANGA_SIMD_BLOCK_BUDGET must be passed by configure (SIMD_BLOCK_FLAGS)"
#endif
enum { SIMD_BLOCK_VECS = CHANGA_SIMD_BLOCK_MULT };
static_assert(SIMD_BLOCK_VECS >= 1 && (SIMD_BLOCK_VECS & (SIMD_BLOCK_VECS - 1)) == 0,
	      "CHANGA_SIMD_BLOCK_MULT must be a power of two");
static_assert(10 * SIMD_BLOCK_VECS * sizeof(SSEcosmoType) <= CHANGA_SIMD_BLOCK_BUDGET,
	      "CHANGA_SIMD_BLOCK_MULT exceeds the termBatchSoA stack budget at this SIMD width");

/// FORCE_SOA_FIELDS is the number of per-particle cosmoType arrays in
/// ActiveSoA (px through az), so one bind() buffer holds
/// FORCE_SOA_FIELDS * n values.
enum { FORCE_SOA_FIELDS = 10 };

/// SoA of one bucket's active particles, with FORCE_SOA_FIELDS arrays of n
/// lanes each. There is no padding: termBatchSoA loads and stores a partial
/// final vector through a zero-filled staging copy (loadLanes, storeLanes).
/// @var n  Number of active particles.
/// @var px..az  Pointers into the caller's storage: position, softening, mass,
///            and dtGrav inputs; potential and acceleration outputs.
struct ActiveSoA {
  int n;
  cosmoType *px, *py, *pz, *soft, *mass, *dtGrav, *potential, *ax, *ay, *az;

  /// Default constructor, initializes n to zero.
  ActiveSoA() : n(0) {}

  /// Points the fields at base, which must hold FORCE_SOA_FIELDS * count values.
  void bind(cosmoType *base, int count) {
    n = count;
    px = base;
    py = px + n;
    pz = py + n;
    soft = pz + n;
    mass = soft + n;
    dtGrav = mass + n;
    potential = dtGrav + n;
    ax = potential + n;
    ay = ax + n;
    az = ay + n;
  }

  /// Copies the AoS particles act[0..n) into the SoA.
  void gather(GravityParticle **act) {
    for (int i = 0; i < n; ++i) {
      const GravityParticle *p = act[i];
      px[i] = p->position.x;
      py[i] = p->position.y;
      pz[i] = p->position.z;
      soft[i] = p->soft;
      mass[i] = p->mass;
      dtGrav[i] = p->dtGrav;
      potential[i] = p->potential;
      ax[i] = p->treeAcceleration.x;
      ay[i] = p->treeAcceleration.y;
      az[i] = p->treeAcceleration.z;
    }
  }
};

/// Loads valid (<= SSE_VECTOR_WIDTH) lanes from p. Lanes past valid are zero.
inline SSEcosmoType loadLanes(const cosmoType *p, int valid) {
  if (valid == SSE_VECTOR_WIDTH)
    return sseLoad(p);
  alignas(64) cosmoType tmp[SSE_VECTOR_WIDTH] = {};
  for (int l = 0; l < valid; ++l)
    tmp[l] = p[l];
  return sseLoad(tmp);
}

/// Stores the first valid (<= SSE_VECTOR_WIDTH) lanes of v to p.
inline void storeLanes(cosmoType *p, SSEcosmoType v, int valid) {
  if (valid == SSE_VECTOR_WIDTH) {
    sseStore(p, v);
    return;
  }
  alignas(64) cosmoType tmp[SSE_VECTOR_WIDTH];
  sseStore(tmp, v);
  for (int l = 0; l < valid; ++l)
    p[l] = tmp[l];
}

/// Pass-scoped state for one bucket's active particles. Only valid inside
/// withBucketSoA, which owns the storage behind every pointer here.
/// Node and particle terms share one walk-ordered queue: order[k] >= 0
/// indexes nodes, order[k] < 0 indexes parts as ~order[k]. flushTerms
/// applies them in that order, so each particle's accumulation matches the
/// scalar walk. Each queue holds up to TERM_BATCH_MAX entries.
/// @var soa     SoA of the active particles.
/// @var nodes   Queued node terms (copied moments, walk order).
/// @var parts   Queued particle terms (offset + position precomputed).
/// @var order   Walk-order index into nodes (>= 0) or parts (~value < 0).
struct BucketSoA {
  ActiveSoA soa;
  BucketNodeTerm *nodes;
  BucketPartTerm *parts;
  int *order;
  int nNodes, nParts, nOrder;
};

/// Inner (u < 1) and outer (1 <= u < 2) spline terms a1, b1, a2, b2 shared by
/// SPLINEQNative and SPLINENative. The caller supplies u because the two
/// callers compute it with different rounding (dih/dir vs r*dih).
/// @param dih  2/twoh per lane.
/// @param dir  1/r per lane.
/// @param u    2r/twoh per lane.
inline
void splineInnerOuter(SSEcosmoType dih, SSEcosmoType dir, SSEcosmoType u,
		      SSEcosmoType &a1, SSEcosmoType &b1,
		      SSEcosmoType &a2, SSEcosmoType &b2)
{
  a1 = dih*(COSMO_CONST(7.0)/COSMO_CONST(5.0)
	    - COSMO_CONST(2.0)/COSMO_CONST(3.0)*u*u
	    + COSMO_CONST(3.0)/COSMO_CONST(10.0)*u*u*u*u
	    - COSMO_CONST(1.0)/COSMO_CONST(10.0)*u*u*u*u*u);
  b1 = dih*dih*dih*(COSMO_CONST(4.0)/COSMO_CONST(3.0)
		    - COSMO_CONST(6.0)/COSMO_CONST(5.0)*u*u
		    + COSMO_CONST(1.0)/COSMO_CONST(2.0)*u*u*u);
  a2 = COSMO_CONST(-1.0)/COSMO_CONST(15.0)*dir
    + dih*(COSMO_CONST(8.0)/COSMO_CONST(5.0)
	   - COSMO_CONST(4.0)/COSMO_CONST(3.0)*u*u + u*u*u
	   - COSMO_CONST(3.0)/COSMO_CONST(10.0)*u*u*u*u
	   + COSMO_CONST(1.0)/COSMO_CONST(30.0)*u*u*u*u*u);
  b2 = COSMO_CONST(-1.0)/COSMO_CONST(15.0)*dir*dir*dir
    + dih*dih*dih*(COSMO_CONST(8.0)/COSMO_CONST(3.0) - COSMO_CONST(3.0)*u
		   + COSMO_CONST(6.0)/COSMO_CONST(5.0)*u*u
		   - COSMO_CONST(1.0)/COSMO_CONST(6.0)*u*u*u);
}

/// Spline softening with higher derivative terms c and d for quadrupole
/// spline softening (Stadel, Dec. 94). See (A1) and (A2) of TREESPH
/// (Hernquist & Katz, ApJS 70, 1989).
/// @param invr   1/r per lane.
/// @param r2     Squared distance per lane.
/// @param twoh   Softening length (2h) per lane.
/// @param a,b,c,d  [out] Potential and derivative factors per lane.
inline
void SPLINEQNative(SSEcosmoType invr, SSEcosmoType r2, SSEcosmoType twoh,
	     SSEcosmoType& a, SSEcosmoType& b,
	     SSEcosmoType& c, SSEcosmoType& d)
{
  SSEcosmoType dir = invr;
  SSEMask select0 = r2 < twoh * twoh;
  // Common case: no lane inside the softening radius. Same arithmetic as the
  // a0..d0 regime below, so results are bit-identical.
  if (sseNone(select0)) {
    a = dir;
    b = dir*dir*dir;
    c = COSMO_CONST(3.0)*b*dir*dir;
    d = COSMO_CONST(5.0)*c*dir*dir;
    return;
  }
  // Every regime is evaluated on all lanes and then selected per lane.
  // Lanes outside a regime may hold inf/NaN; the selects discard them.
  SSEcosmoType dih = COSMO_CONST(2.0)/twoh;
  SSEcosmoType u = dih/dir;
  SSEMask select1 = u < COSMO_CONST(1.0);

  // Direct powers, evaluated left to right.
  SSEcosmoType a0 = dir;
  SSEcosmoType b0 = a0*a0*a0;
  SSEcosmoType c0 = COSMO_CONST(3.0)*b0*a0*a0;
  SSEcosmoType d0 = COSMO_CONST(5.0)*c0*a0*a0;

  SSEcosmoType a1, b1, a2, b2;
  splineInnerOuter(dih, dir, u, a1, b1, a2, b2);
  SSEcosmoType c1 = dih*dih*dih*dih*dih*(COSMO_CONST(12.0)/COSMO_CONST(5.0)
					 - COSMO_CONST(3.0)/COSMO_CONST(2.0)*u);
  SSEcosmoType d1 = COSMO_CONST(3.0)/COSMO_CONST(2.0)*dih*dih*dih*dih*dih
    *dih*dir;

  SSEcosmoType c2 = COSMO_CONST(-1.0)/COSMO_CONST(5.0)*dir*dir*dir*dir*dir
    + COSMO_CONST(3.0)*dih*dih*dih*dih*dir
    + dih*dih*dih*dih*dih*(COSMO_CONST(-12.0)/COSMO_CONST(5.0)
			   + COSMO_CONST(1.0)/COSMO_CONST(2.0)*u);
  SSEcosmoType d2 = -dir*dir*dir*dir*dir*dir*dir
    + COSMO_CONST(3.0)*dih*dih*dih*dih*dir*dir*dir
    - COSMO_CONST(1.0)/COSMO_CONST(2.0)*dih*dih*dih*dih*dih*dih*dir;

  a = sseSelect(select0, sseSelect(select1, a1, a2), a0);
  b = sseSelect(select0, sseSelect(select1, b1, b2), b0);
  c = sseSelect(select0, sseSelect(select1, c1, c2), c0);
  d = sseSelect(select0, sseSelect(select1, d1, d2), d0);
}
/// Native SPLINE on SIMD lanes (std::experimental::simd). Computes the
/// potential factor a and force factor b per lane. With u = 2r / twoh, the
/// regimes are r >= twoh (plain 1/r), 1 <= u < 2 (outer spline), and
/// u < 1 (inner spline). Every regime is evaluated and selected per lane.
/// @param r2    Squared distance per lane.
/// @param twoh  Softening length (2h) per lane.
/// @param a     [out] Potential factor per lane.
/// @param b     [out] Force factor per lane (a*a*a in the plain regime).
inline
void SPLINENative(SSEcosmoType r2, SSEcosmoType twoh,
	    SSEcosmoType &a, SSEcosmoType &b)
{
  SSEcosmoType r = sqrt(r2);
  SSEMask select0 = r < twoh;
  if (sseNone(select0)) {
    a = COSMO_CONST(1.0)/r;
    b = a*a*a;
    return;
  }
  // Every regime is evaluated on all lanes and then selected per lane.
  // Lanes outside a regime may hold inf/NaN; the selects discard them.
  SSEcosmoType dih = COSMO_CONST(2.0)/twoh;
  SSEcosmoType u = r * dih;
  SSEcosmoType dir = COSMO_CONST(1.0)/r;
  SSEMask select1 = u < COSMO_CONST(1.0);

  // Direct powers, evaluated left to right.
  SSEcosmoType a0 = dir;
  SSEcosmoType b0 = a0 * a0 * a0;

  SSEcosmoType a1, b1, a2, b2;
  splineInnerOuter(dih, dir, u, a1, b1, a2, b2);

  a = sseSelect(select0, sseSelect(select1, a1, a2), a0);
  b = sseSelect(select0, sseSelect(select1, b1, b2), b0);
}
//
// Return true if the soften nodes overlap, or if the source node's
// softening overlaps the bounding box; i.e. the forces involve softening
// @param node Node to test
// @param myNode
// @param offset Periodic offset applied to node
//
inline
int openSoftening(Tree::GenericTreeNode *node, Tree::GenericTreeNode *myNode,
		  Vector3D<cosmoType> offset)
{
  Sphere<cosmoType> s(node->moments.cm + offset, 2.0*node->moments.soft);
  Sphere<cosmoType> myS(myNode->moments.cm, 2.0*myNode->moments.soft);
  if(Space::intersect(myS, s))
      return true;
  return Space::intersect(myNode->boundingBox, s);
}

#ifdef CMK_VERSION_BLUEGENE
static int forProgress = 0;
#endif

// Masked SIMD kernel over SoA lanes. Terms are applied in queue
// order for every register, so each lane accumulates exactly as master's
// scalar walk (nodeBucketForce, partBucketForce) does. Positions and
// accelerations are carried as separate x, y, z native_simd registers rather
// than Vector3D, so the kernel uses no Vector3D.
/// @param nodes  Queued node terms, indexed by order[k] >= 0 (may be null
///               when nt has no nodes).
/// @param parts  Queued particle terms, indexed by ~order[k] < 0.
/// @param order  Walk-order list of term indices, length nt.
/// @param nt     Number of queued terms to apply.
/// @param s      SoA whose force fields are accumulated in place.
inline void termBatchSoA(const BucketNodeTerm *nodes,
			 const BucketPartTerm *parts,
			 const int *order, int nt,
			 const ActiveSoA &s) {
  const int blkLanes = SIMD_BLOCK_VECS * SSE_VECTOR_WIDTH;
  for (int ib=0; ib<s.n; ib+=blkLanes) {
#ifdef CMK_VERSION_BLUEGENE
    if (++forProgress > 200) {
      forProgress = 0;
#ifdef COSMO_EVENTS
      traceUserEvents(networkProgressUE);
#endif
      CmiNetworkProgress();
    }
#endif
    const int vecsLeft = (s.n - ib + SSE_VECTOR_WIDTH - 1) / SSE_VECTOR_WIDTH;
    const int nv = vecsLeft < SIMD_BLOCK_VECS ? vecsLeft : SIMD_BLOCK_VECS;
    SSEcosmoType packedX[SIMD_BLOCK_VECS], packedY[SIMD_BLOCK_VECS];
    SSEcosmoType packedZ[SIMD_BLOCK_VECS];
    SSEcosmoType accX[SIMD_BLOCK_VECS], accY[SIMD_BLOCK_VECS];
    SSEcosmoType accZ[SIMD_BLOCK_VECS];
    SSEcosmoType packedPotential[SIMD_BLOCK_VECS];
    SSEcosmoType packedMass[SIMD_BLOCK_VECS];
    SSEcosmoType packedDtGrav[SIMD_BLOCK_VECS];
    SSEcosmoType packedSoft[SIMD_BLOCK_VECS];
    for (int u=0; u<nv; ++u) {
      const int i = ib + u*SSE_VECTOR_WIDTH;
      const int valid = std::min(SSE_VECTOR_WIDTH, s.n - i);
      packedX[u] = loadLanes(s.px + i, valid);
      packedY[u] = loadLanes(s.py + i, valid);
      packedZ[u] = loadLanes(s.pz + i, valid);
      accX[u] = loadLanes(s.ax + i, valid);
      accY[u] = loadLanes(s.ay + i, valid);
      accZ[u] = loadLanes(s.az + i, valid);
      packedPotential[u] = loadLanes(s.potential + i, valid);
      packedMass[u] = loadLanes(s.mass + i, valid);
      packedDtGrav[u] = loadLanes(s.dtGrav + i, valid);
      packedSoft[u] = loadLanes(s.soft + i, valid);
    }
    for (int k=0; k<nt; ++k) {
      if (order[k] < 0) {
        const BucketPartTerm &p = parts[~order[k]];
        // Term broadcasts are shared by every vector in the block.
        const SSEcosmoType offX(p.off.x), offY(p.off.y), offZ(p.off.z);
        const SSEcosmoType baseX(p.base.x), baseY(p.base.y), baseZ(p.base.z);
        const SSEcosmoType pMass(p.mass);
        const SSEcosmoType pSoft(p.soft);
        for (int u=0; u<nv; ++u) {
          SSEcosmoType rx = (-packedX[u] + offX) + baseX;
          SSEcosmoType ry = (-packedY[u] + offY) + baseY;
          SSEcosmoType rz = (-packedZ[u] + offZ) + baseZ;
          SSEcosmoType rsq = rx*rx + ry*ry + rz*rz;
          SSEcosmoType twoh = pSoft + packedSoft[u];
          SSEMask select = rsq > COSMO_CONST(0.0);
          // Matches master's partBucketForce: no active lane, skip spline and update.
          if (sseNone(select)) continue;
          SSEcosmoType a, b;
          SPLINENative(rsq, twoh, a, b);
          a = sseAnd(select, a);
          b = sseAnd(select, b);
          SSEcosmoType idt2 = (packedMass[u] + pMass) * b;
          idt2 = sseMax(idt2, packedDtGrav[u]);
          SSEcosmoType bm = b * pMass;
          accX[u] += rx * bm;
          accY[u] += ry * bm;
          accZ[u] += rz * bm;
          packedPotential[u] -= pMass * a;
          packedDtGrav[u] = idt2;
        }
        continue;
      }
      const MultipoleMoments &m = nodes[order[k]].m;
      const Vector3D<cosmoType> &cm = nodes[order[k]].cm;
      const SSEcosmoType cmX(cm.x), cmY(cm.y), cmZ(cm.z);
      const SSEcosmoType mTotal(CONVERT_TO_COSMO_TYPE m.totalMass);
#ifndef HEXADECAPOLE
      // Node-wide broadcasts, shared by every vector in the block.
      const SSEcosmoType nSoft(CONVERT_TO_COSMO_TYPE m.soft);
      const SSEcosmoType qxx(CONVERT_TO_COSMO_TYPE m.xx);
      const SSEcosmoType qxy(CONVERT_TO_COSMO_TYPE m.xy);
      const SSEcosmoType qxz(CONVERT_TO_COSMO_TYPE m.xz);
      const SSEcosmoType qyy(CONVERT_TO_COSMO_TYPE m.yy);
      const SSEcosmoType qyz(CONVERT_TO_COSMO_TYPE m.yz);
      const SSEcosmoType qzz(CONVERT_TO_COSMO_TYPE m.zz);
      const SSEcosmoType tr = COSMO_CONST(0.5)*(qxx + qyy + qzz);
#endif
      for (int u=0; u<nv; ++u) {
        SSEcosmoType rx = packedX[u] - cmX;
        SSEcosmoType ry = packedY[u] - cmY;
        SSEcosmoType rz = packedZ[u] - cmZ;
        SSEcosmoType rsq = rx*rx + ry*ry + rz*rz;
        SSEMask select = rsq > COSMO_CONST(0.0);
        // Self and tail lanes only: nothing to accumulate.
        if (sseNone(select)) continue;
        // Masked-off lanes get inf or NaN here. The output masks below
        // replace them with zero, so no separate input mask is needed.
        SSEcosmoType dir = COSMO_CONST(1.0)/sqrt(rsq);
#ifdef HEXADECAPOLE
        SSEcosmoType dirM = sseAnd(select, dir);
        SSEcosmoType magai;
        momEvalFmomrcmNative(&m.mom, m.getRadius(), dirM, rx, ry, rz,
			     &packedPotential[u], &accX[u], &accY[u], &accZ[u],
			     &magai);
        SSEcosmoType idt2 = (packedMass[u] + m.totalMass)*dirM*dirM*dirM;
#else
        SSEcosmoType twoh = nSoft + packedSoft[u];
        SSEcosmoType a, b, c, d;
        SPLINEQNative(dir, rsq, twoh, a, b, c, d);
        a = sseAnd(select, a);
        b = sseAnd(select, b);
        c = sseAnd(select, c);
        d = sseAnd(select, d);
        SSEcosmoType qix = qxx*rx + qxy*ry + qxz*rz;
        SSEcosmoType qiy = qxy*rx + qyy*ry + qyz*rz;
        SSEcosmoType qiz = qxz*rx + qyz*ry + qzz*rz;
        SSEcosmoType qir = COSMO_CONST(0.5)*(qix*rx + qiy*ry + qiz*rz);
        SSEcosmoType qir3 = b*mTotal + d*qir - c*tr;
        packedPotential[u] -= mTotal*a + c * qir - b * tr;
        accX[u] -= rx*qir3 - qix*c;
        accY[u] -= ry*qir3 - qiy*c;
        accZ[u] -= rz*qir3 - qiz*c;
        SSEcosmoType idt2 = (packedMass[u] + mTotal)*b;
#endif
        idt2 = sseMax(idt2, packedDtGrav[u]);
        packedDtGrav[u] = idt2;
      }
    }
    for (int u=0; u<nv; ++u) {
      const int i = ib + u*SSE_VECTOR_WIDTH;
      const int valid = std::min(SSE_VECTOR_WIDTH, s.n - i);
      storeLanes(s.ax + i, accX[u], valid);
      storeLanes(s.ay + i, accY[u], valid);
      storeLanes(s.az + i, accZ[u], valid);
      storeLanes(s.potential + i, packedPotential[u], valid);
      storeLanes(s.dtGrav + i, packedDtGrav[u], valid);
    }
  }
}

/// Applies all queued node and particle terms to the bucket's SoA in walk
/// order, then clears the queues.
/// @param bs  [in/out] Bucket whose term queues are drained into bs.soa.
inline void flushTerms(BucketSoA &bs) {
  if (bs.nOrder == 0)
    return;
  termBatchSoA(bs.nodes, bs.parts, bs.order, bs.nOrder, bs.soa);
  bs.nNodes = bs.nParts = bs.nOrder = 0;
}

/// @brief Gravity opening criterion for a bucket walk.
/// @param node Source node to be tested
/// @param bucketNode Target bucket
/// @param offset Offset of periodic replica
/// @return True if the node's opening radius intersects the
/// boundingBox of the bucket, i.e. the node needs to be opened.

inline bool
openCriterionBucket(Tree::GenericTreeNode *node,
                   Tree::GenericTreeNode *bucketNode,
                   Vector3D<cosmoType> offset // Offset of node
                   ) {

#if COSMO_STATS > 0
  node->used = true;
#endif
  // Always open node if this many particles or fewer.
  const int nMinParticleNode = 6;
  if(node->particleCount <= nMinParticleNode) {
      return true;
      }

  // Note that some of this could be pre-calculated into an "opening radius"
  cosmoType radius = TreeStuff::opening_geometry_factor * node->moments.getRadius() / theta;
  if(radius < node->moments.getRadius())
      radius = node->moments.getRadius();

  Sphere<cosmoType> s(node->moments.cm + offset, radius);

#ifdef HEXADECAPOLE
  if(!Space::intersect(bucketNode->boundingBox, s)) {
      // Well separated, now check softening
      if(!openSoftening(node, bucketNode, offset)) {
	  return false; // passed both tests: will be a Hex interaction
      }
      else {        // Open as monopole?
        radius = TreeStuff::opening_geometry_factor*node->moments.getRadius()/thetaMono;
      Sphere<cosmoType> sM(node->moments.cm + offset, radius);
      return Space::intersect(bucketNode->boundingBox, sM);
      }
      }
  return true;
#else
  return Space::intersect(bucketNode->boundingBox, s);
#endif
}

/// @brief Gravity opening criterion for "double walk".
/// @param node Source node to be tested
/// @param myNode Target node
/// @param offset Offset for periodic replica
/// @return -1 if there is an intersection
///    0 if no intersection
///    +1 if completely contained
///
/// This is the criterion described in Stadel(2001): if no
/// intersection, then the node is valid for all particles in myNode.
/// If completely contained then it needs to be opened for all
/// particles in myNode.  If a partial intersection, then node needs
/// to be checked by the children of myNode.  If myNode is already a
/// bucket, then only returns 0 or 1 are possible.

inline int openCriterionNode(Tree::GenericTreeNode *node,
                    Tree::GenericTreeNode *myNode,
                    Vector3D<cosmoType> offset
                    ) {

#if COSMO_STATS > 0
  node->used = true;
#endif
  // Always open node if this many particles or fewer.
  const int nMinParticleNode = 6;
  if(node->particleCount <= nMinParticleNode) {
      return 1;
      }

  // Note that some of this could be pre-calculated into an "opening radius"
  cosmoType radius = TreeStuff::opening_geometry_factor * node->moments.getRadius() / theta;
  if(radius < node->moments.getRadius())
      radius = node->moments.getRadius();

  Sphere<cosmoType> s(node->moments.cm + offset, radius);

  if(myNode->getType()==Tree::Bucket || myNode->getType()==Tree::CachedBucket || myNode->getType()==Tree::NonLocalBucket){
    if(Space::intersect(myNode->boundingBox, s))
        return 1;
    else
#ifdef HEXADECAPOLE
        {
        // Well separated, now check softening
        if(!openSoftening(node, myNode, offset)) {
            return 0;   // passed both tests: will be a Hex interaction
            }
        else {      // Open as monopole?
          radius = TreeStuff::opening_geometry_factor*node->moments.getRadius()/thetaMono;
            Sphere<cosmoType> sM(node->moments.cm + offset, radius);
            if(Space::intersect(myNode->boundingBox, sM))
                return 1;
            else
                return 0;
            }
        }
#else
    return 0;
#endif
    }
    else{
        if(Space::intersect(myNode->boundingBox, s)){
            if(Space::contained(myNode->boundingBox,s))
                return 1;
            else
                return -1;
        }
        else
#ifdef HEXADECAPOLE
            {
            // Well separated, now check softening
            if(!openSoftening(node, myNode, offset)) {
                return 0;   // passed both tests: will be a Hex interaction
                }
            else {      // Open as monopole?
                radius = TreeStuff::opening_geometry_factor*node->moments.getRadius()/thetaMono;
                Sphere<cosmoType> sM(node->moments.cm + offset, radius);
                if(Space::intersect(myNode->boundingBox, sM))
                    return 1;
                else
                    return 0;
                }
            }
#else
        return 0;
#endif
    }
}

/// Queues one source particle's term on the staged bucket (flushed at
/// TERM_BATCH_MAX).
/// @param part       Source particle.
/// @param offset     Periodic offset applied to the source.
/// @param bs         Staged bucket state.
/// @return           Number of active particles in the bucket.
inline int partBucketForceNative(ExternalGravityParticle *part,
			   Vector3D<cosmoType> offset, BucketSoA &bs) {
  bs.order[bs.nOrder++] = ~bs.nParts;
  bs.parts[bs.nParts++] = BucketPartTerm{offset, part->position,
					 part->mass, part->soft};
  if (bs.nOrder >= TERM_BATCH_MAX)
    flushTerms(bs);
  return bs.soa.n;
}

/// Native bucket kernel for master's nodeBucketForce. Queues the node moments
/// on the staged bucket, or a particle term if softening opens the node.
/// @param node       Source tree node.
/// @param req        Bucket node the walk is evaluating.
/// @param offset     Periodic offset applied to the node.
/// @param bs         Staged bucket state.
/// @return           Number of active particles in the bucket.
inline int nodeBucketForceNative(Tree::GenericTreeNode *node,
			   Tree::GenericTreeNode *req,
			   Vector3D<cosmoType> offset, BucketSoA &bs) {
  const MultipoleMoments &m = node->moments;
  Vector3D<cosmoType> cm(m.cm + offset);
#ifdef HEXADECAPOLE
  if(openSoftening(node, req, offset)) {
    bs.order[bs.nOrder++] = ~bs.nParts;
    bs.parts[bs.nParts++] = BucketPartTerm{offset, m.cm,
					   m.totalMass, m.soft};
    if (bs.nOrder >= TERM_BATCH_MAX)
      flushTerms(bs);
    return bs.soa.n;
  }
#endif
  bs.order[bs.nOrder++] = bs.nNodes;
  bs.nodes[bs.nNodes++] = BucketNodeTerm{m, cm};
  if (bs.nOrder >= TERM_BATCH_MAX)
    flushTerms(bs);
  return bs.soa.n;
}

/// Runs body against a pass-scoped BucketSoA holding the bucket's active
/// particles (rung >= activeRung). The active list lives on the stack via
/// alloca. The SoA and term queues share one heap block, allocated at the
/// start of the pass and freed at its end. Body must call only the native
/// bucket kernels, since the AoS is written back after body returns.
/// @param particles   AoS particles of the TreePiece.
/// @param bucket      Bucket node whose particle range is staged.
/// @param activeRung  Lowest rung treated as active.
/// @param body        Callable taking BucketSoA& and returning the computed count.
/// @return            The value returned by body.
template <class F>
// noinline keeps the alloca'd active list released on each call. If inlined
// into a caller loop, the stack would grow with every bucket.
#if defined(__GNUC__)
__attribute__((noinline))
#endif
inline int withBucketSoA(GravityParticle *particles,
			 Tree::GenericTreeNode *bucket, int activeRung, F body) {
  static_assert(std::is_trivially_copyable<BucketNodeTerm>::value,
		"BucketNodeTerm is staged in raw storage");
  static_assert(std::is_trivially_copyable<BucketPartTerm>::value,
		"BucketPartTerm is staged in raw storage");
  const int first = bucket->firstParticle;
  const int last = bucket->lastParticle;
  GravityParticle **act = (GravityParticle **)
    alloca(sizeof(GravityParticle *) * (last - first + 1));
  int n = 0;
  for (int j = first; j <= last; ++j) {
    if (particles[j].rung >= activeRung)
      act[n++] = &particles[j];
  }

  // Each sub-block starts on a 64-byte boundary, and the block itself is 64-byte aligned.
  const size_t nodeBytes = sizeof(BucketNodeTerm) * TERM_BATCH_MAX;
  const size_t partBytes = sizeof(BucketPartTerm) * TERM_BATCH_MAX;
  const size_t soaBytes = sizeof(cosmoType) * FORCE_SOA_FIELDS * n;
  const size_t ordBytes = sizeof(int) * TERM_BATCH_MAX;
  const size_t offParts = (nodeBytes + 63) & ~size_t(63);
  const size_t offSoa = (offParts + partBytes + 63) & ~size_t(63);
  const size_t offOrd = (offSoa + soaBytes + 63) & ~size_t(63);
  const size_t blockBytes = (offOrd + ordBytes + 63) & ~size_t(63);
  char *block = (char *)aligned_alloc(64, blockBytes);
  if (!block)
    abort();

  BucketSoA bs;
  bs.nodes = reinterpret_cast<BucketNodeTerm *>(block);
  bs.parts = reinterpret_cast<BucketPartTerm *>(block + offParts);
  bs.order = reinterpret_cast<int *>(block + offOrd);
  bs.nNodes = bs.nParts = bs.nOrder = 0;
  bs.soa.bind(reinterpret_cast<cosmoType *>(block + offSoa), n);
  bs.soa.gather(act);

  int computed = body(bs);
  flushTerms(bs);
  for (int i = 0; i < n; ++i) {
    GravityParticle *p = act[i];
    p->treeAcceleration.x = bs.soa.ax[i];
    p->treeAcceleration.y = bs.soa.ay[i];
    p->treeAcceleration.z = bs.soa.az[i];
    p->potential = bs.soa.potential[i];
    p->dtGrav = bs.soa.dtGrav[i];
  }
  free(block);
  return computed;
}

// Master-signature entry points for the remote-chunk and keep-local paths in
// Compute.cpp. Each call stages the bucket `req` for one interaction.
inline int partBucketForce(ExternalGravityParticle *part,
			   Tree::GenericTreeNode *req,
			   GravityParticle *particles,
			   Vector3D<cosmoType> offset, int activeRung) {
  return withBucketSoA(particles, req, activeRung, [&](BucketSoA &bs) {
    return partBucketForceNative(part, offset, bs);
  });
}

// Batched partBucketForce for `count` contiguous source particles against one
// staged bucket. The bucket is staged and written back once, not per source.
// Returns the sum of the per-source counts, which equals calling partBucketForce
// for each source and summing the results.
inline int partBucketForceRange(ExternalGravityParticle *part, int count,
				Tree::GenericTreeNode *req,
				GravityParticle *particles,
				Vector3D<cosmoType> offset, int activeRung) {
  return withBucketSoA(particles, req, activeRung, [&](BucketSoA &bs) {
    int computed = 0;
    for (int i = 0; i < count; ++i)
      computed += partBucketForceNative(&part[i], offset, bs);
    return computed;
  });
}

inline int nodeBucketForce(Tree::GenericTreeNode *node,
			   Tree::GenericTreeNode *req,
			   GravityParticle *particles,
			   Vector3D<cosmoType> offset, int activeRung) {
  return withBucketSoA(particles, req, activeRung, [&](BucketSoA &bs) {
    return nodeBucketForceNative(node, req, offset, bs);
  });
}

#endif
