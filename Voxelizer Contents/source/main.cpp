//Computational Fabrication Assignment #1
// By David Levin 2014
#include <iostream>
#include <vector>
#include <cstdlib>
#include "../include/CompFab.h"
#include "../include/Mesh.h"

//Ray-Triangle Intersection
//Returns 1 if triangle and ray intersect, 0 otherwise
int rayTriangleIntersection(CompFab::Ray &ray, CompFab::Triangle &triangle)
{
    using namespace CompFab;
    const Vec3 &v0 = triangle.m_v1, &v1 = triangle.m_v2, &v2 = triangle.m_v3;

    // Moller-Trumbore ray-triangle intersection (no backface culling).
    Vec3 edge1 = v1 - v0;
    Vec3 edge2 = v2 - v0;
    Vec3 pvec = ray.m_direction % edge2;
    double det = edge1 * pvec;
    if (std::fabs(det) < EPSILON)
        return 0;

    double invDet = 1.0 / det;
    Vec3 tvec = ray.m_origin - v0;
    double u = (tvec * pvec) * invDet;
    if (u < -EPSILON || u > 1.0 + EPSILON)
        return 0;

    Vec3 qvec = tvec % edge1;
    double v = (ray.m_direction * qvec) * invDet;
    if (v < -EPSILON || u + v > 1.0 + EPSILON)
        return 0;

    double t = (edge2 * qvec) * invDet;
    return (t > EPSILON) ? 1 : 0;
}

//Triangle list (global)
typedef std::vector<CompFab::Triangle> TriangleList;

TriangleList g_triangleList;
CompFab::VoxelGrid *g_voxelGrid;

//Number of intersections with surface made by a ray originating at voxel and cast in direction.
int numSurfaceIntersections(CompFab::Vec3 &voxelPos, CompFab::Vec3 &dir)
{
    unsigned int numHits = 0;
    CompFab::Vec3 dirNorm = dir;
    dirNorm.normalize();
    CompFab::Ray ray(voxelPos, dirNorm);
    for (size_t t = 0; t < g_triangleList.size(); ++t)
        numHits += rayTriangleIntersection(ray, g_triangleList[t]);
    return numHits;
}

bool loadMesh(char *filename, unsigned int dim)
{
    g_triangleList.clear();
    
    Mesh *tempMesh = new Mesh(filename, true);
    
    CompFab::Vec3 v1, v2, v3;

    // Copy triangles to global list.
    for(unsigned int tri = 0; tri < tempMesh->t.size(); ++tri)
    {
        v1 = tempMesh->v[tempMesh->t[tri][0]];
        v2 = tempMesh->v[tempMesh->t[tri][1]];
        v3 = tempMesh->v[tempMesh->t[tri][2]];
        g_triangleList.push_back(CompFab::Triangle(v1, v3, v2));
    }

    //Create Voxel Grid
    CompFab::Vec3 bbMax, bbMin;
    BBox(*tempMesh, bbMin, bbMax);
    
    //Build Voxel Grid
    double bbX = bbMax[0] - bbMin[0];
    double bbY = bbMax[1] - bbMin[1];
    double bbZ = bbMax[2] - bbMin[2];
    double spacing;
    
    if(bbX > bbY && bbX > bbZ)
    {
        spacing = bbX/(double)(dim-2);
    } else if(bbY > bbX && bbY > bbZ) {
        spacing = bbY/(double)(dim-2);
    } else {
        spacing = bbZ/(double)(dim-2);
    }
    
    CompFab::Vec3 hspacing(0.5*spacing, 0.5*spacing, 0.5*spacing);
    
    g_voxelGrid = new CompFab::VoxelGrid(bbMin-hspacing, dim, dim, dim, spacing);

    delete tempMesh;
    
    return true;
   
}

void saveVoxelsToObj(const char * outfile)
{
    Mesh box;
    Mesh mout;
    int nx = g_voxelGrid->m_dimX;
    int ny = g_voxelGrid->m_dimY;
    int nz = g_voxelGrid->m_dimZ;
    double spacing = g_voxelGrid->m_spacing;
    const CompFab::Vec3 &lowerLeft = g_voxelGrid->m_lowerLeft;

    CompFab::Vec3 hspacing(0.5*spacing, 0.5*spacing, 0.5*spacing);

    for (int ii = 0; ii < nx; ii++) {
        for (int jj = 0; jj < ny; jj++) {
            for (int kk = 0; kk < nz; kk++) {
                if(!g_voxelGrid->isInside(ii,jj,kk)){
                    continue;
                }
                // Voxel center in same world space as mesh (for correct placement in viewers)
                CompFab::Vec3 coord(
                    lowerLeft[0] + (ii + 0.5) * spacing,
                    lowerLeft[1] + (jj + 0.5) * spacing,
                    lowerLeft[2] + (kk + 0.5) * spacing);
                CompFab::Vec3 box0 = coord - hspacing;
                CompFab::Vec3 box1 = coord + hspacing;
                makeCube(box, box0, box1);
                mout.append(box);
            }
        }
    }

    mout.save_obj(outfile);
}


int main(int argc, char **argv)
{

    unsigned int dim = 32; //dimension of voxel grid (e.g. 32x32x32)

    if (argc < 3) {
        std::cout << "Usage: Voxelizer InputMeshFilename OutputMeshFilename [dim]\n";
        exit(0);
    }
    if (argc >= 4)
        dim = (unsigned int)std::atoi(argv[3]);
    
    std::cout << "Load Mesh : " << argv[1] << " (grid " << dim << "x" << dim << "x" << dim << ")\n";
    loadMesh(argv[1], dim);
    

    
    //Cast ray, check if voxel is inside or outside
    //even number of surface intersections = outside (OUT then IN then OUT)
    // odd number = inside (IN then OUT)
    // Use a non-axis-aligned ray to avoid edge/vertex degeneracies.
    CompFab::Vec3 direction(1.0, 0.371390676f, 0.694746591f);
    unsigned int nx = g_voxelGrid->m_dimX, ny = g_voxelGrid->m_dimY, nz = g_voxelGrid->m_dimZ;
    double spacing = g_voxelGrid->m_spacing;
    const CompFab::Vec3 &lowerLeft = g_voxelGrid->m_lowerLeft;

#pragma omp parallel for
    for (unsigned int i = 0; i < nx; ++i) {
        for (unsigned int j = 0; j < ny; ++j) {
            for (unsigned int k = 0; k < nz; ++k) {
                CompFab::Vec3 voxelPos(
                    lowerLeft[0] + (i + 0.5) * spacing,
                    lowerLeft[1] + (j + 0.5) * spacing,
                    lowerLeft[2] + (k + 0.5) * spacing);
                int numHits = numSurfaceIntersections(voxelPos, direction);
                g_voxelGrid->isInside(i, j, k) = (numHits % 2 == 1);
            }
        }
    }

    //Write out voxel data as obj
    saveVoxelsToObj(argv[2]);
    
    delete g_voxelGrid;
}
