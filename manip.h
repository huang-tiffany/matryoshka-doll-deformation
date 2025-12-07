#ifndef MANIP_H
#define MANIP_H
#include <Eigen/Eigen>
#include <igl/copyleft/cgal/intersect_other.h>
#include <igl/per_vertex_normals.h>
#include <igl/copyleft/cgal/mesh_boolean.h>

Eigen::MatrixXd resize_mesh(Eigen::MatrixXd V, double scale);
double volume(const Eigen::MatrixXd &V, const Eigen::MatrixXi &F);
double search_scale(const Eigen::MatrixXd &V, const Eigen::MatrixXi &F,
                    const Eigen::MatrixXd &V_top, const Eigen::MatrixXi &F_top,
                    const Eigen::MatrixXd &V_bottom, const Eigen::MatrixXi &F_bottom, Eigen::RowVector3d translation);

bool meshes_intersect(
    const Eigen::MatrixXd &VA, const Eigen::MatrixXi &FA,
    const Eigen::MatrixXd &VB, const Eigen::MatrixXi &FB);

Eigen::MatrixXd offset_along_normals(const Eigen::MatrixXd &V, const Eigen::MatrixXi &F, double offset);

std::pair<Eigen::MatrixXd, Eigen::MatrixXi> create_shell(const Eigen::MatrixXd &V, const Eigen::MatrixXi &F, double offset);

bool split_mesh(const Eigen::MatrixXd &V, const Eigen::MatrixXi &F, Eigen::MatrixXd &top_vertices, Eigen::MatrixXi &top_faces, Eigen::VectorXi &top_indices, Eigen::MatrixXd &bottom_vertices, Eigen::MatrixXi &bottom_faces, Eigen::VectorXi &bottom_indices, double y_coord);
bool split_mesh_open(const Eigen::MatrixXd &V_in, const Eigen::MatrixXi &F_in,
                     Eigen::MatrixXd &top_V, Eigen::MatrixXi &top_F,
                     Eigen::MatrixXd &bottom_V, Eigen::MatrixXi &bottom_F,
                     double y_coord);

bool split_shell_halves(const Eigen::MatrixXd &V_in, const Eigen::MatrixXi &F_in,
                        Eigen::MatrixXd &top_V, Eigen::MatrixXi &top_F,
                        Eigen::MatrixXd &bottom_V, Eigen::MatrixXi &bottom_F,
                        double y_coord, double offset);

#endif // MANIP_H
