//! 3D: vectors, meshes, a camera, and wireframe or flat-shaded rendering.
//!
//! Coordinates are right-handed with y up; the camera looks from +z
//! towards the origin. Faces wind anticlockwise when seen from outside.
//!
//! ```no_run
//! use pixel_art::prelude::*;
//! use pixel_art::three::{Camera, Mesh, Vec3};
//!
//! let mut s = Screen::new(1);
//! let cube = Mesh::cube().rotated(25.0, 35.0, 0.0);
//! s.solid(&cube, &Camera::default(), &[RED, YELLOW, WHITE], Vec3::new(-1.0, 1.0, 1.0));
//! ```

use crate::screen::{Ink, Screen};
use std::f64::consts::TAU;
use std::ops::{Add, Mul, Neg, Sub};

/// How far light wraps round onto faces turned away from it (0 = pure
/// Lambert).
const WRAP: f64 = 0.4;

/// A 3D vector.
#[derive(Copy, Clone, Debug, PartialEq, Default)]
pub struct Vec3 {
    /// x (right)
    pub x: f64,
    /// y (up)
    pub y: f64,
    /// z (towards the viewer)
    pub z: f64,
}

impl Vec3 {
    /// A vector.
    pub const fn new(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3 { x, y, z }
    }

    /// Dot product.
    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    /// Cross product.
    pub fn cross(self, o: Vec3) -> Vec3 {
        Vec3::new(self.y * o.z - self.z * o.y, self.z * o.x - self.x * o.z, self.x * o.y - self.y * o.x)
    }

    /// Length.
    pub fn length(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// Unit vector in the same direction (zero stays zero).
    pub fn normalized(self) -> Vec3 {
        let l = self.length();
        if l == 0.0 {
            self
        } else {
            self * (1.0 / l)
        }
    }

    /// Rotate about the x axis by `deg` degrees.
    pub fn rotate_x(self, deg: f64) -> Vec3 {
        let (s, c) = deg.to_radians().sin_cos();
        Vec3::new(self.x, self.y * c - self.z * s, self.y * s + self.z * c)
    }

    /// Rotate about the y axis by `deg` degrees.
    pub fn rotate_y(self, deg: f64) -> Vec3 {
        let (s, c) = deg.to_radians().sin_cos();
        Vec3::new(self.x * c + self.z * s, self.y, -self.x * s + self.z * c)
    }

    /// Rotate about the z axis by `deg` degrees.
    pub fn rotate_z(self, deg: f64) -> Vec3 {
        let (s, c) = deg.to_radians().sin_cos();
        Vec3::new(self.x * c - self.y * s, self.x * s + self.y * c, self.z)
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, k: f64) -> Vec3 {
        Vec3::new(self.x * k, self.y * k, self.z * k)
    }
}
impl Neg for Vec3 {
    type Output = Vec3;
    fn neg(self) -> Vec3 {
        Vec3::new(-self.x, -self.y, -self.z)
    }
}
impl From<(f64, f64, f64)> for Vec3 {
    fn from(t: (f64, f64, f64)) -> Vec3 {
        Vec3::new(t.0, t.1, t.2)
    }
}

/// A polygon mesh.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Mesh {
    /// Vertex positions.
    pub vertices: Vec<Vec3>,
    /// Faces as lists of vertex indices, anticlockwise from outside.
    pub faces: Vec<Vec<usize>>,
    /// Draw both sides of faces (open surfaces) instead of culling back
    /// faces.
    pub two_sided: bool,
}

impl Mesh {
    /// A mesh from vertices and faces.
    pub fn new(vertices: Vec<Vec3>, faces: Vec<Vec<usize>>) -> Mesh {
        Mesh { vertices, faces, two_sided: false }
    }

    /// A cube from −1 to 1 on each axis.
    pub fn cube() -> Mesh {
        let v = (0..8)
            .map(|i| {
                let b = |k| if i & (1 << k) != 0 { 1.0 } else { -1.0 };
                Vec3::new(b(0), b(1), b(2))
            })
            .collect();
        let faces = vec![
            vec![0, 1, 3, 2],
            vec![4, 6, 7, 5],
            vec![0, 4, 5, 1],
            vec![2, 3, 7, 6],
            vec![0, 2, 6, 4],
            vec![1, 5, 7, 3],
        ];
        Mesh::new(v, faces).oriented_convex()
    }

    /// A regular tetrahedron inscribed in the unit sphere.
    pub fn tetrahedron() -> Mesh {
        let s = 1.0 / 3f64.sqrt();
        let v = vec![Vec3::new(s, s, s), Vec3::new(s, -s, -s), Vec3::new(-s, s, -s), Vec3::new(-s, -s, s)];
        Mesh::from_edge_triangles(v)
    }

    /// A regular octahedron inscribed in the unit sphere.
    pub fn octahedron() -> Mesh {
        let v = vec![
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, -1.0),
        ];
        Mesh::from_edge_triangles(v)
    }

    /// A regular icosahedron inscribed in the unit sphere.
    pub fn icosahedron() -> Mesh {
        let p = (1.0 + 5f64.sqrt()) / 2.0;
        let mut v = Vec::new();
        for &a in &[-1.0, 1.0] {
            for &b in &[-p, p] {
                v.push(Vec3::new(0.0, a, b));
                v.push(Vec3::new(a, b, 0.0));
                v.push(Vec3::new(b, 0.0, a));
            }
        }
        let v = v.into_iter().map(Vec3::normalized).collect();
        Mesh::from_edge_triangles(v)
    }

    /// A regular dodecahedron inscribed in the unit sphere (the dual of the
    /// icosahedron).
    pub fn dodecahedron() -> Mesh {
        let ico = Mesh::icosahedron();
        let verts: Vec<Vec3> = ico.faces.iter().map(|f| ico.centroid(f).normalized()).collect();
        let faces = (0..ico.vertices.len())
            .map(|vi| {
                let axis = ico.vertices[vi];
                let mut around: Vec<usize> = ico
                    .faces
                    .iter()
                    .enumerate()
                    .filter(|(_, f)| f.contains(&vi))
                    .map(|(fi, _)| fi)
                    .collect();
                let u = (verts[around[0]] - axis * verts[around[0]].dot(axis)).normalized();
                let w = axis.cross(u);
                around.sort_by(|&a, &b| {
                    let ang = |i: usize| verts[i].dot(w).atan2(verts[i].dot(u));
                    ang(a).total_cmp(&ang(b))
                });
                around
            })
            .collect();
        Mesh::new(verts, faces).oriented_convex()
    }

    /// A UV sphere of radius 1.
    pub fn sphere(lat: usize, lon: usize) -> Mesh {
        let (lat, lon) = (lat.max(2), lon.max(3));
        let mut v = vec![Vec3::new(0.0, 1.0, 0.0)];
        for i in 1..lat {
            let th = std::f64::consts::PI * i as f64 / lat as f64;
            for j in 0..lon {
                let ph = TAU * j as f64 / lon as f64;
                v.push(Vec3::new(th.sin() * ph.cos(), th.cos(), th.sin() * ph.sin()));
            }
        }
        v.push(Vec3::new(0.0, -1.0, 0.0));
        let bottom = v.len() - 1;
        let ring = |i: usize, j: usize| 1 + (i - 1) * lon + (j % lon);
        let mut faces = Vec::new();
        for j in 0..lon {
            faces.push(vec![0, ring(1, j + 1), ring(1, j)]);
            faces.push(vec![bottom, ring(lat - 1, j), ring(lat - 1, j + 1)]);
        }
        for i in 1..lat - 1 {
            for j in 0..lon {
                faces.push(vec![ring(i, j), ring(i, j + 1), ring(i + 1, j + 1), ring(i + 1, j)]);
            }
        }
        Mesh::new(v, faces).oriented_convex()
    }

    /// A torus around the y axis: ring radius `big_r`, tube radius `r`.
    pub fn torus(big_r: f64, r: f64, ring_steps: usize, tube_steps: usize) -> Mesh {
        let (nu, nv) = (ring_steps.max(3), tube_steps.max(3));
        let mut v = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            let u = TAU * i as f64 / nu as f64;
            for j in 0..nv {
                let w = TAU * j as f64 / nv as f64;
                let d = big_r + r * w.cos();
                v.push(Vec3::new(d * u.cos(), r * w.sin(), d * u.sin()));
            }
        }
        let idx = |i: usize, j: usize| (i % nu) * nv + (j % nv);
        let mut faces = Vec::new();
        for i in 0..nu {
            for j in 0..nv {
                faces.push(vec![idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)]);
            }
        }
        let mut m = Mesh::new(v, faces);
        m.orient(|c| {
            let ring = Vec3::new(c.x, 0.0, c.z).normalized() * big_r;
            c - ring
        });
        m
    }

    /// A height-field surface `y = f(x, z)` over a grid, as a two-sided
    /// mesh of quads.
    pub fn surface(
        f: impl Fn(f64, f64) -> f64,
        x_range: (f64, f64),
        z_range: (f64, f64),
        nx: usize,
        nz: usize,
    ) -> Mesh {
        let (nx, nz) = (nx.max(1), nz.max(1));
        let mut v = Vec::new();
        for i in 0..=nz {
            let z = z_range.0 + (z_range.1 - z_range.0) * i as f64 / nz as f64;
            for j in 0..=nx {
                let x = x_range.0 + (x_range.1 - x_range.0) * j as f64 / nx as f64;
                v.push(Vec3::new(x, f(x, z), z));
            }
        }
        let idx = |i: usize, j: usize| i * (nx + 1) + j;
        let mut faces = Vec::new();
        for i in 0..nz {
            for j in 0..nx {
                faces.push(vec![idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)]);
            }
        }
        Mesh { vertices: v, faces, two_sided: true }
    }

    /// Faces from every triangle of vertices separated by the shortest
    /// edge length (works for the deltahedral Platonic solids).
    fn from_edge_triangles(v: Vec<Vec3>) -> Mesh {
        let n = v.len();
        let mut min = f64::INFINITY;
        for i in 0..n {
            for j in i + 1..n {
                min = min.min((v[i] - v[j]).length());
            }
        }
        let close = |a: usize, b: usize| ((v[a] - v[b]).length() - min).abs() < 1e-6 * min.max(1.0);
        let mut faces = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                for k in j + 1..n {
                    if close(i, j) && close(j, k) && close(i, k) {
                        faces.push(vec![i, j, k]);
                    }
                }
            }
        }
        Mesh::new(v, faces).oriented_convex()
    }

    fn centroid(&self, f: &[usize]) -> Vec3 {
        f.iter().fold(Vec3::default(), |a, &i| a + self.vertices[i]) * (1.0 / f.len() as f64)
    }

    /// Newell's method normal of a face (not normalised).
    pub fn face_normal(&self, f: &[usize]) -> Vec3 {
        let mut n = Vec3::default();
        for k in 0..f.len() {
            let (a, b) = (self.vertices[f[k]], self.vertices[f[(k + 1) % f.len()]]);
            n.x += (a.y - b.y) * (a.z + b.z);
            n.y += (a.z - b.z) * (a.x + b.x);
            n.z += (a.x - b.x) * (a.y + b.y);
        }
        n
    }

    /// Reverse faces whose normal points against `outward(centroid)`.
    pub fn orient(&mut self, outward: impl Fn(Vec3) -> Vec3) {
        for i in 0..self.faces.len() {
            let f = self.faces[i].clone();
            let c = self.centroid(&f);
            if self.face_normal(&f).dot(outward(c)) < 0.0 {
                self.faces[i].reverse();
            }
        }
    }

    fn oriented_convex(mut self) -> Mesh {
        let centre = self.vertices.iter().fold(Vec3::default(), |a, &v| a + v) * (1.0 / self.vertices.len().max(1) as f64);
        self.orient(|c| c - centre);
        self
    }

    /// The unique edges of all faces.
    pub fn edges(&self) -> Vec<(usize, usize)> {
        let mut e: Vec<(usize, usize)> = self
            .faces
            .iter()
            .flat_map(|f| (0..f.len()).map(move |k| (f[k], f[(k + 1) % f.len()])))
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect();
        e.sort_unstable();
        e.dedup();
        e
    }

    /// Apply a function to every vertex.
    pub fn transformed(&self, f: impl Fn(Vec3) -> Vec3) -> Mesh {
        Mesh { vertices: self.vertices.iter().map(|&v| f(v)).collect(), faces: self.faces.clone(), two_sided: self.two_sided }
    }

    /// Rotate about x, then y, then z (degrees).
    pub fn rotated(&self, rx: f64, ry: f64, rz: f64) -> Mesh {
        self.transformed(|v| v.rotate_x(rx).rotate_y(ry).rotate_z(rz))
    }

    /// Scale uniformly.
    pub fn scaled(&self, k: f64) -> Mesh {
        self.transformed(|v| v * k)
    }

    /// Move by an offset.
    pub fn translated(&self, d: Vec3) -> Mesh {
        self.transformed(|v| v + d)
    }
}

/// A simple camera on the +z axis looking at the origin.
#[derive(Clone, Debug, PartialEq)]
pub struct Camera {
    /// Distance from the origin. Smaller values exaggerate perspective.
    pub distance: f64,
    /// Logical screen units per world unit at the origin.
    pub scale: f64,
    /// Screen position of the origin.
    pub centre: (f64, f64),
    /// Perspective (true) or orthographic (false) projection.
    pub perspective: bool,
}

impl Default for Camera {
    fn default() -> Camera {
        Camera { distance: 6.0, scale: 300.0, centre: (640.0, 512.0), perspective: true }
    }
}

impl Camera {
    /// Project a point to screen coordinates plus depth (larger = nearer).
    /// `None` if it is behind the camera.
    pub fn project(&self, v: Vec3) -> Option<(f64, f64, f64)> {
        if self.perspective {
            let dz = self.distance - v.z;
            if dz <= 1e-3 {
                return None;
            }
            let k = self.scale * self.distance / dz;
            Some((self.centre.0 + v.x * k, self.centre.1 + v.y * k, v.z))
        } else {
            Some((self.centre.0 + v.x * self.scale, self.centre.1 + v.y * self.scale, v.z))
        }
    }

    /// The direction from a point towards the camera.
    fn to_eye(&self, p: Vec3) -> Vec3 {
        if self.perspective {
            (Vec3::new(0.0, 0.0, self.distance) - p).normalized()
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        }
    }
}

impl Screen {
    /// Draw every edge of a mesh in the foreground colour.
    pub fn wireframe(&mut self, mesh: &Mesh, cam: &Camera) -> &mut Self {
        let proj: Vec<Option<(f64, f64, f64)>> = mesh.vertices.iter().map(|&v| cam.project(v)).collect();
        for (a, b) in mesh.edges() {
            if let (Some(p), Some(q)) = (proj[a], proj[b]) {
                self.line(p.0, p.1, q.0, q.1);
            }
        }
        self
    }

    /// Draw only the edges of faces turned towards the camera: hidden-line
    /// removal for convex solids.
    pub fn wireframe_hidden(&mut self, mesh: &Mesh, cam: &Camera) -> &mut Self {
        let proj: Vec<Option<(f64, f64, f64)>> = mesh.vertices.iter().map(|&v| cam.project(v)).collect();
        let mut edges = Vec::new();
        for f in &mesh.faces {
            let c = f.iter().fold(Vec3::default(), |a, &i| a + mesh.vertices[i]) * (1.0 / f.len() as f64);
            if mesh.face_normal(f).dot(cam.to_eye(c)) <= 0.0 {
                continue;
            }
            for k in 0..f.len() {
                let (a, b) = (f[k], f[(k + 1) % f.len()]);
                edges.push((a.min(b), a.max(b)));
            }
        }
        edges.sort_unstable();
        edges.dedup();
        for (a, b) in edges {
            if let (Some(p), Some(q)) = (proj[a], proj[b]) {
                self.line(p.0, p.1, q.0, q.1);
            }
        }
        self
    }

    /// Render a mesh as flat-shaded polygons (painter's algorithm), each
    /// face dithered along `ramp` by how directly it faces `light`.
    pub fn solid(&mut self, mesh: &Mesh, cam: &Camera, ramp: &[u8], light: Vec3) -> &mut Self {
        self.solid_outlined(mesh, cam, ramp, light, None)
    }

    /// Like [`solid`](Screen::solid), also outlining each face in a colour.
    pub fn solid_outlined(
        &mut self,
        mesh: &Mesh,
        cam: &Camera,
        ramp: &[u8],
        light: Vec3,
        outline: Option<u8>,
    ) -> &mut Self {
        let l = light.normalized();
        // (depth, projected outline, brightness)
        type Face = (f64, Vec<(f64, f64)>, f64);
        let mut polys: Vec<Face> = Vec::new();
        for f in &mesh.faces {
            if f.len() < 3 {
                continue;
            }
            let c = f.iter().fold(Vec3::default(), |a, &i| a + mesh.vertices[i]) * (1.0 / f.len() as f64);
            let mut n = mesh.face_normal(f).normalized();
            let facing = n.dot(cam.to_eye(c));
            if facing <= 0.0 {
                if !mesh.two_sided {
                    continue;
                }
                n = -n;
            }
            let pts: Option<Vec<(f64, f64)>> = f.iter().map(|&i| cam.project(mesh.vertices[i]).map(|p| (p.0, p.1))).collect();
            let Some(pts) = pts else { continue };
            // Wrap-around lighting: faces turned slightly away still catch
            // some light, so silhouettes don't vanish into the background.
            let t = ((n.dot(l) + WRAP) / (1.0 + WRAP)).max(0.0);
            let depth = f.iter().map(|&i| mesh.vertices[i].z).sum::<f64>() / f.len() as f64;
            polys.push((depth, pts, t));
        }
        polys.sort_by(|a, b| a.0.total_cmp(&b.0)); // far (smaller z) first
        for (_, pts, t) in polys {
            self.shade_polygon(&pts, ramp, |_, _| t);
            if let Some(c) = outline {
                let saved = self.fg.clone();
                self.fg = crate::pattern::Paint::Colour(c);
                self.polygon(&pts);
                self.fg = saved;
            }
        }
        self
    }

    /// True hidden-line drawing for any mesh, convex or not: faces are
    /// painted back to front in the graphics *background* paint and
    /// outlined in the foreground, so nearer faces hide what is behind.
    pub fn hidden_line(&mut self, mesh: &Mesh, cam: &Camera) -> &mut Self {
        let mut polys: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for f in &mesh.faces {
            if f.len() < 3 {
                continue;
            }
            let c = f.iter().fold(Vec3::default(), |a, &i| a + mesh.vertices[i]) * (1.0 / f.len() as f64);
            if !mesh.two_sided && mesh.face_normal(f).dot(cam.to_eye(c)) <= 0.0 {
                continue;
            }
            let pts: Option<Vec<(f64, f64)>> = f.iter().map(|&i| cam.project(mesh.vertices[i]).map(|p| (p.0, p.1))).collect();
            if let Some(pts) = pts {
                let depth = f.iter().map(|&i| mesh.vertices[i].z).sum::<f64>() / f.len() as f64;
                polys.push((depth, pts));
            }
        }
        polys.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, pts) in polys {
            let abs: Vec<(f64, f64)> = pts.iter().map(|&(x, y)| self.abs(x, y)).collect();
            self.polygon_abs(&abs, Ink::Bg, crate::raster::FillRule::NonZero, false);
            self.polygon(&pts);
        }
        self
    }

    /// Draw a 3D polyline (e.g. the Lorenz attractor) through a camera.
    pub fn polyline_3d(&mut self, pts: &[Vec3], cam: &Camera) -> &mut Self {
        let mut run: Vec<(f64, f64)> = Vec::new();
        for &p in pts {
            match cam.project(p) {
                Some(q) => run.push((q.0, q.1)),
                None => {
                    if run.len() > 1 {
                        self.polyline(&run);
                    }
                    run.clear();
                }
            }
        }
        if run.len() > 1 {
            self.polyline(&run);
        }
        self
    }

    /// Plot 3D points as single pixels.
    pub fn points_3d(&mut self, pts: &[Vec3], cam: &Camera) -> &mut Self {
        for &p in pts {
            if let Some(q) = cam.project(p) {
                let (ax, ay) = self.abs(q.0, q.1);
                let (px, py) = self.px_of(ax, ay);
                self.put(px, py, Ink::Fg);
            }
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn platonic_solids_have_right_counts() {
        let counts = [
            (Mesh::tetrahedron(), 4, 4, 6),
            (Mesh::cube(), 8, 6, 12),
            (Mesh::octahedron(), 6, 8, 12),
            (Mesh::icosahedron(), 12, 20, 30),
            (Mesh::dodecahedron(), 20, 12, 30),
        ];
        for (m, v, f, e) in counts {
            assert_eq!((m.vertices.len(), m.faces.len(), m.edges().len()), (v, f, e));
        }
    }

    #[test]
    fn faces_point_outwards() {
        for m in [Mesh::cube(), Mesh::icosahedron(), Mesh::dodecahedron(), Mesh::sphere(6, 8)] {
            for f in &m.faces {
                let c = f.iter().fold(Vec3::default(), |a, &i| a + m.vertices[i]);
                assert!(m.face_normal(f).dot(c) > 0.0);
            }
        }
    }
}
