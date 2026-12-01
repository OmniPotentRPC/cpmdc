`libcpmdc_neb` projects one interior climbing-image band force from three
images, their energies, and the true force.
The session does not call it, and existing calculations stay on their present
path.
Goswami, Gunde, and Jónsson, Enhanced climbing image nudged elastic band method
with Hessian eigenmode alignment, Frontiers in Chemistry 14, 1807063 (2026),
doi:10.3389/fchem.2026.1807063, restate the standard climbing image band force
as equations 4 to 8 of their preprint, and this projection implements that
force.
Their own method, a hybrid with minimum mode following, is not implemented here.
