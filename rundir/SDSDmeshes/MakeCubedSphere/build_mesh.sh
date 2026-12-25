# Create a cubed sphere mesh and store it in mesh_output
cp QUAD.INP ./cubed-sphere-msh/rundir
cd ./cubed-sphere-msh/rundir/
./cubed_sphere
cd ./../..
mv ./cubed-sphere-msh/rundir/sun.cel ./cubed-sphere-msh/rundir/sun.vrt ./make_bnd/rundir/
rm ./cubed-sphere-msh/rundir/tec_mesh.dat

cp QUAD.INP ./make_bnd/rundir
mv ./make_bnd/rundir/sun.cel ./make_bnd/rundir/ori_mesh.cel
mv ./make_bnd/rundir/sun.vrt ./make_bnd/rundir/ori_mesh.vrt
cd ./make_bnd/rundir/
./convert3d
cd ./../..
mv ./make_bnd/rundir/sun* ./mesh_output
rm ./make_bnd/rundir/ori_mesh*

