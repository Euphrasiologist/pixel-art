//! 3D: vectors, meshes, a simple camera, and wireframe, hidden-line and
//! flat-shaded solid rendering.
//!
//! # Coordinate system
//!
//! World space is right-handed: **x** points right, **y** up and **z** out
//! of the screen towards the viewer. The [`Camera`] sits on the +z axis
//! looking back at the origin, so a larger z is nearer. The camera cannot
//! turn: to see an object from another side, rotate the object
//! ([`Mesh::rotated`]).
//!
//! Angles are in **degrees**. A positive angle turns anticlockwise when you
//! look along the axis from its positive end back towards the origin (the
//! right-hand rule):
//!
//! | Rotation | Positive angle | 90° takes |
//! |---|---|---|
//! | [`Vec3::rotate_x`] | tips the top towards the viewer | +y to +z |
//! | [`Vec3::rotate_y`] | swings the front to the right | +z to +x |
//! | [`Vec3::rotate_z`] | turns anticlockwise on screen | +x to +y |
//!
//! # Meshes and winding
//!
//! A [`Mesh`] is a list of vertices plus faces, each face a list of vertex
//! indices. Faces wind **anticlockwise when seen from outside**, so the
//! [Newell normal](Mesh::face_normal) (by the right-hand rule) points
//! outwards. The renderers use it to remove back faces and to light
//! faces. All the built-in constructors orient their faces this way; for
//! your own meshes call [`Mesh::orient`].
//!
//! | Constructor | Shape | Size | Vertices, faces, edges |
//! |---|---|---|---|
//! | [`Mesh::tetrahedron`] | regular tetrahedron | in the unit sphere | 4, 4 triangles, 6 |
//! | [`Mesh::cube`] | cube | −1 to 1 on each axis | 8, 6 squares, 12 |
//! | [`Mesh::octahedron`] | regular octahedron | vertices at ±1 on the axes | 6, 8 triangles, 12 |
//! | [`Mesh::dodecahedron`] | regular dodecahedron | in the unit sphere | 20, 12 pentagons, 30 |
//! | [`Mesh::icosahedron`] | regular icosahedron | in the unit sphere | 12, 20 triangles, 30 |
//! | [`Mesh::sphere`] | UV sphere, poles on the y axis | radius 1 | depends on resolution |
//! | [`Mesh::torus`] | torus round the y axis | radii `R` and `r` | depends on resolution |
//! | [`Mesh::surface`] | height field `y = f(x, z)` | your ranges | depends on resolution |
//!
//! # Rendering
//!
//! | Method | Draws | Hidden surfaces |
//! |---|---|---|
//! | [`Screen::wireframe`] | every edge | none: see-through |
//! | [`Screen::wireframe_hidden`] | edges of front faces | culling: exact for one convex solid |
//! | [`Screen::hidden_line`] | face outlines | painter's algorithm, background fill |
//! | [`Screen::solid`] | flat-shaded, dithered faces | culling + painter's algorithm |
//! | [`Screen::solid_outlined`] | as `solid`, plus outlines | as `solid` |
//! | [`Screen::polyline_3d`] | a 3D path | none |
//! | [`Screen::points_3d`] | single pixels | none |
//!
//! *Culling* skips faces whose front points away from the camera.
//!
//! Lines and outlines use the graphics foreground colour and `GCOL` action,
//! and everything is clipped to the graphics window. Nothing is cleared
//! first: draw the background, then the mesh.
//!
//! The *painter's algorithm* sorts faces by the average z of their
//! vertices and paints them from far to near, so nearer faces cover
//! farther ones. That is exact for a single convex solid and good for most
//! smooth meshes, but faces that intersect, or a long face next to small
//! ones, can be drawn in the wrong order. Meshes drawn by separate calls
//! are not sorted against each other: draw the farthest first.
//!
//! # Lighting
//!
//! [`Screen::solid`] lights each face by the angle between its outward unit
//! normal `n` and the unit direction *towards* the light `l`, with a little
//! "wrap-around" so that faces side-on to the light are not black:
//!
//! ```text
//! t = max(0, (n·l + 0.4) / 1.4)
//! ```
//!
//! `t` picks a colour from the ramp: 0 is `ramp[0]`, the darkest, and 1 is
//! the last entry, the brightest; in between it is dithered with the
//! screen's current dither. A face pointing straight at the light gets
//! `t = 1`, one side-on to it `t ≈ 0.29`, and one turned 114° or more away
//! `t = 0`.
//!
//! # Example
//!
//! ```
//! use pixel_art::prelude::*;
//! use pixel_art::three::{Camera, Mesh, Vec3};
//!
//! let mut s = Screen::new(1);
//! s.palette(1, RED).palette(2, YELLOW).palette(3, WHITE);
//! let cube = Mesh::cube().rotated(25.0, 35.0, 0.0);
//! let light = Vec3::new(-1.0, 1.0, 1.0);          // from the upper left, in front
//! s.solid(&cube, &Camera::default(), &[1, 2, 3], light);
//! assert_ne!(s.pixel_at(640, 512), Some(0));       // the cube covers the centre
//! ```

use crate::screen::{Ink, Screen};
use std::f64::consts::TAU;
use std::ops::{Add, Mul, Neg, Sub};

/// How far light wraps round onto faces turned away from it (0 = pure
/// Lambert shading).
///
/// [`Screen::solid_outlined`] computes a face's brightness as
/// `t = max(0, (n·l + WRAP) / (1 + WRAP))`, so with 0.4 a face side-on to
/// the light gets `t ≈ 0.29` and only faces turned more than about 114°
/// away (`n·l < −0.4`) get the darkest ramp colour. That keeps silhouettes
/// from vanishing into the background.
const WRAP: f64 = 0.4;

/// A 3D vector or point, in world coordinates.
///
/// x points right, y up and z towards the viewer (out of the screen). It
/// supports `+` and `-` with another `Vec3`, unary `-`, and `*` by an
/// `f64` on the right (`v * 2.0`; `2.0 * v` does not compile). A tuple
/// `(x, y, z)` converts with `Vec3::from` or `.into()`.
///
/// # Examples
///
/// ```
/// use pixel_art::three::Vec3;
/// let a = Vec3::new(1.0, 2.0, 3.0);
/// let b: Vec3 = (1.0, 0.0, 0.0).into();
/// assert_eq!(a + b, Vec3::new(2.0, 2.0, 3.0));
/// assert_eq!(a - b, Vec3::new(0.0, 2.0, 3.0));
/// assert_eq!(a * 2.0, Vec3::new(2.0, 4.0, 6.0));
/// assert_eq!(-b, Vec3::new(-1.0, 0.0, 0.0));
/// assert_eq!(a.dot(b), 1.0);
/// ```
#[derive(Copy, Clone, Debug, PartialEq, Default)]
pub struct Vec3 {
    /// Rightwards component (screen x).
    pub x: f64,
    /// Upwards component (screen y).
    pub y: f64,
    /// Component towards the viewer, out of the screen. Larger is nearer
    /// the [`Camera`].
    pub z: f64,
}

impl Vec3 {
    /// The vector `(x, y, z)`. `const`, so it can be used in constants.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// const LIGHT: Vec3 = Vec3::new(-1.0, 1.0, 1.0);
    /// assert_eq!(LIGHT.y, 1.0);
    /// ```
    pub const fn new(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3 { x, y, z }
    }

    /// Dot product `a·b = ax·bx + ay·by + az·bz`.
    ///
    /// Equal to `length(a) · length(b) · cos θ`, where θ is the angle
    /// between them: positive when they point the same general way, 0 when
    /// perpendicular, negative when opposed. For unit vectors it is the
    /// cosine itself, which is how faces are lit.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// let x = Vec3::new(1.0, 0.0, 0.0);
    /// assert_eq!(x.dot(Vec3::new(0.0, 5.0, 0.0)), 0.0);    // perpendicular
    /// assert_eq!(x.dot(Vec3::new(-2.0, 1.0, 0.0)), -2.0);  // opposed
    /// ```
    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    /// Cross product `a × b`: a vector perpendicular to both.
    ///
    /// Its direction follows the right-hand rule (`x × y = z`) and its
    /// length is `length(a) · length(b) · sin θ`, twice the area of the
    /// triangle the two vectors span. `b × a = −(a × b)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// let x = Vec3::new(1.0, 0.0, 0.0);
    /// let y = Vec3::new(0.0, 1.0, 0.0);
    /// assert_eq!(x.cross(y), Vec3::new(0.0, 0.0, 1.0));
    /// assert_eq!(y.cross(x), Vec3::new(0.0, 0.0, -1.0));
    /// ```
    pub fn cross(self, o: Vec3) -> Vec3 {
        Vec3::new(self.y * o.z - self.z * o.y, self.z * o.x - self.x * o.z, self.x * o.y - self.y * o.x)
    }

    /// Euclidean length `√(x² + y² + z²)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// assert_eq!(Vec3::new(2.0, 3.0, 6.0).length(), 7.0);
    /// ```
    pub fn length(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// The unit vector (length 1) pointing the same way. The zero vector is
    /// returned unchanged rather than becoming `NaN`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// assert_eq!(Vec3::new(0.0, 0.0, 2.0).normalized(), Vec3::new(0.0, 0.0, 1.0));
    /// assert!((Vec3::new(1.0, 2.0, 3.0).normalized().length() - 1.0).abs() < 1e-12);
    /// assert_eq!(Vec3::default().normalized(), Vec3::default());
    /// ```
    pub fn normalized(self) -> Vec3 {
        let l = self.length();
        if l == 0.0 {
            self
        } else {
            self * (1.0 / l)
        }
    }

    /// Rotate about the x axis by `deg` **degrees**.
    ///
    /// `y' = y·cos θ − z·sin θ`, `z' = y·sin θ + z·cos θ`, x unchanged. A
    /// positive angle turns +y towards +z: the top of an object tips
    /// towards the viewer.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// let v = Vec3::new(0.0, 1.0, 0.0).rotate_x(90.0);
    /// assert!(v.y.abs() < 1e-12 && (v.z - 1.0).abs() < 1e-12);   // up → towards the viewer
    /// ```
    pub fn rotate_x(self, deg: f64) -> Vec3 {
        let (s, c) = deg.to_radians().sin_cos();
        Vec3::new(self.x, self.y * c - self.z * s, self.y * s + self.z * c)
    }

    /// Rotate about the y axis by `deg` **degrees**.
    ///
    /// `x' = x·cos θ + z·sin θ`, `z' = −x·sin θ + z·cos θ`, y unchanged. A
    /// positive angle turns +z towards +x: the front of an object swings to
    /// the right (anticlockwise seen from above).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// let v = Vec3::new(0.0, 0.0, 1.0).rotate_y(90.0);
    /// assert!((v.x - 1.0).abs() < 1e-12 && v.z.abs() < 1e-12);   // front → right
    /// ```
    pub fn rotate_y(self, deg: f64) -> Vec3 {
        let (s, c) = deg.to_radians().sin_cos();
        Vec3::new(self.x * c + self.z * s, self.y, -self.x * s + self.z * c)
    }

    /// Rotate about the z axis by `deg` **degrees**.
    ///
    /// `x' = x·cos θ − y·sin θ`, `y' = x·sin θ + y·cos θ`, z unchanged. A
    /// positive angle turns +x towards +y: anticlockwise as seen on screen.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Vec3;
    /// let v = Vec3::new(1.0, 0.0, 0.0).rotate_z(90.0);
    /// assert!(v.x.abs() < 1e-12 && (v.y - 1.0).abs() < 1e-12);   // right → up
    /// ```
    pub fn rotate_z(self, deg: f64) -> Vec3 {
        let (s, c) = deg.to_radians().sin_cos();
        Vec3::new(self.x * c - self.y * s, self.x * s + self.y * c, self.z)
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    /// Component-wise sum `(ax + bx, ay + by, az + bz)`; also moves a
    /// point by an offset.
    fn add(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl Sub for Vec3 {
    type Output = Vec3;
    /// Component-wise difference; `b - a` is the vector from point `a` to
    /// point `b`.
    fn sub(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for Vec3 {
    type Output = Vec3;
    /// Scale every component by `k` (`v * k`; the scalar goes on the
    /// right).
    fn mul(self, k: f64) -> Vec3 {
        Vec3::new(self.x * k, self.y * k, self.z * k)
    }
}
impl Neg for Vec3 {
    type Output = Vec3;
    /// The opposite vector `(−x, −y, −z)`.
    fn neg(self) -> Vec3 {
        Vec3::new(-self.x, -self.y, -self.z)
    }
}
impl From<(f64, f64, f64)> for Vec3 {
    /// `(x, y, z)` → `Vec3::new(x, y, z)`.
    fn from(t: (f64, f64, f64)) -> Vec3 {
        Vec3::new(t.0, t.1, t.2)
    }
}

/// A polygon mesh: vertices, and faces that index into them.
///
/// Faces are polygons with any number of corners (3 or more to be filled),
/// listed **anticlockwise as seen from outside**, so that each face's
/// [`face_normal`](Mesh::face_normal) points outwards. The renderers on
/// [`Screen`] rely on that to cull back faces and to light faces. The
/// built-in constructors all orient their faces this way; fix up a
/// hand-made mesh with [`orient`](Mesh::orient).
///
/// Meshes are values: [`rotated`](Mesh::rotated),
/// [`scaled`](Mesh::scaled), [`translated`](Mesh::translated) and
/// [`transformed`](Mesh::transformed) return new meshes with the same faces.
/// The fields are public, so you can also build or edit them directly.
///
/// # Examples
///
/// ```
/// use pixel_art::three::{Camera, Mesh};
/// use pixel_art::Screen;
///
/// let ico = Mesh::icosahedron();
/// assert_eq!((ico.vertices.len(), ico.faces.len(), ico.edges().len()), (12, 20, 30));
///
/// let mut s = Screen::new(1);
/// s.wireframe_hidden(&ico.rotated(20.0, 30.0, 0.0), &Camera::default());
/// ```
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Mesh {
    /// Vertex positions, in world coordinates (see [`Vec3`]). Faces refer
    /// to them by index.
    pub vertices: Vec<Vec3>,
    /// Faces as lists of indices into [`vertices`](Mesh::vertices), wound
    /// anticlockwise when seen from outside. Faces with fewer than three
    /// vertices are skipped by the filled renderers.
    pub faces: Vec<Vec<usize>>,
    /// Treat faces as two-sided sheets rather than the outside of a closed
    /// solid. `false` for the built-in solids, `true` for
    /// [`Mesh::surface`].
    ///
    /// When `false`, faces whose front points away from the camera are
    /// skipped (back-face culling). When `true`, [`Screen::solid`] draws
    /// them too, lit on the side facing the camera (the normal is flipped),
    /// and [`Screen::hidden_line`] keeps them. Use it for open surfaces,
    /// whose back is visible. [`Screen::wireframe_hidden`] ignores this
    /// flag and always culls; [`Screen::wireframe`] draws every edge anyway.
    pub two_sided: bool,
}

impl Mesh {
    /// A mesh from vertices and faces, one-sided
    /// ([`two_sided`](Mesh::two_sided) `false`).
    ///
    /// The faces are used exactly as given: if you are not sure they wind
    /// anticlockwise from outside, call [`orient`](Mesh::orient) next.
    /// Every index must be less than `vertices.len()`, or drawing will
    /// panic.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// // A square pyramid: base on y = 0, apex on top.
    /// let v = vec![
    ///     Vec3::new(-1.0, 0.0, -1.0), Vec3::new(1.0, 0.0, -1.0),
    ///     Vec3::new(1.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 1.0),
    ///     Vec3::new(0.0, 1.5, 0.0),
    /// ];
    /// let faces = vec![vec![0, 1, 2, 3], vec![0, 1, 4], vec![1, 2, 4], vec![2, 3, 4],
    ///                  vec![3, 0, 4]];
    /// let mut m = Mesh::new(v, faces);
    /// // Fix the winding: every normal should point away from the pyramid's middle.
    /// m.orient(|c| c - Vec3::new(0.0, 0.5, 0.0));
    /// assert!(m.face_normal(&m.faces[0]).y < 0.0);   // the base faces down
    /// assert!(m.face_normal(&m.faces[1]).z < 0.0);   // the back side faces away
    /// assert_eq!(m.edges().len(), 8);
    /// ```
    pub fn new(vertices: Vec<Vec3>, faces: Vec<Vec<usize>>) -> Mesh {
        Mesh { vertices, faces, two_sided: false }
    }

    /// A cube from −1 to 1 on each axis (edge length 2), centred on the
    /// origin: 8 vertices, 6 square faces, 12 edges.
    ///
    /// Vertex `i` is at `(±1, ±1, ±1)`, with bit 0 of `i` choosing the sign
    /// of x, bit 1 y and bit 2 z (set = +1). Its corners are `√3 ≈ 1.73`
    /// from the centre, so it looks bigger than the other solids, which fit
    /// in the unit sphere: `Mesh::cube().scaled(0.577)` matches them.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// let cube = Mesh::cube();
    /// assert_eq!((cube.vertices.len(), cube.faces.len(), cube.edges().len()), (8, 6, 12));
    /// assert_eq!(cube.vertices[0], Vec3::new(-1.0, -1.0, -1.0));
    /// assert_eq!(cube.vertices[7], Vec3::new(1.0, 1.0, 1.0));
    /// ```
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

    /// A regular tetrahedron inscribed in the unit sphere: 4 vertices,
    /// 4 triangles, 6 edges.
    ///
    /// The vertices are alternate corners of a cube,
    /// `(s, s, s)`, `(s, −s, −s)`, `(−s, s, −s)`, `(−s, −s, s)` with
    /// `s = 1/√3`, so every vertex is 1 from the origin and the edges are
    /// `√(8/3) ≈ 1.63` long.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Mesh;
    /// let t = Mesh::tetrahedron();
    /// assert_eq!((t.vertices.len(), t.faces.len(), t.edges().len()), (4, 4, 6));
    /// assert!(t.vertices.iter().all(|v| (v.length() - 1.0).abs() < 1e-12));
    /// ```
    pub fn tetrahedron() -> Mesh {
        let s = 1.0 / 3f64.sqrt();
        let v = vec![Vec3::new(s, s, s), Vec3::new(s, -s, -s), Vec3::new(-s, s, -s), Vec3::new(-s, -s, s)];
        Mesh::from_edge_triangles(v)
    }

    /// A regular octahedron inscribed in the unit sphere: 6 vertices,
    /// 8 triangles, 12 edges.
    ///
    /// The vertices are at ±1 on each axis (`(±1, 0, 0)`, `(0, ±1, 0)`,
    /// `(0, 0, ±1)`), so edges are `√2` long. Seen from the default camera
    /// without rotation it looks like a square standing on a corner.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Mesh;
    /// let o = Mesh::octahedron();
    /// assert_eq!((o.vertices.len(), o.faces.len(), o.edges().len()), (6, 8, 12));
    /// ```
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

    /// A regular icosahedron inscribed in the unit sphere: 12 vertices,
    /// 20 triangles, 30 edges.
    ///
    /// Built from the three golden rectangles `(0, ±1, ±φ)`, `(±1, ±φ, 0)`,
    /// `(±φ, 0, ±1)` (φ = (1 + √5)/2), scaled so every vertex is 1 from
    /// the origin. Edges are about 1.05 long. Twenty faces make it look
    /// almost round when shaded; try it with [`Screen::solid`].
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Mesh;
    /// let m = Mesh::icosahedron();
    /// assert_eq!((m.vertices.len(), m.faces.len(), m.edges().len()), (12, 20, 30));
    /// assert!(m.vertices.iter().all(|v| (v.length() - 1.0).abs() < 1e-12));
    /// ```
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
    /// icosahedron): 20 vertices, 12 pentagons, 30 edges.
    ///
    /// Its vertices are the centres of the [`icosahedron`](Mesh::icosahedron)'s
    /// faces pushed out to the unit sphere, and each pentagon surrounds one
    /// icosahedron vertex.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Mesh;
    /// let m = Mesh::dodecahedron();
    /// assert_eq!((m.vertices.len(), m.faces.len(), m.edges().len()), (20, 12, 30));
    /// assert!(m.faces.iter().all(|f| f.len() == 5));
    /// ```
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

    /// A UV sphere of radius 1 centred on the origin, with its poles on the
    /// y axis, like a globe.
    ///
    /// The sphere is cut into `lat` bands from the north pole `(0, 1, 0)` to
    /// the south pole `(0, −1, 0)` and `lon` segments around. Ring `i`
    /// (`1 ≤ i < lat`) is at polar angle `θ = 180°·i/lat` from +y, and its
    /// vertex `j` at longitude `φ = 360°·j/lon`:
    /// `(sin θ·cos φ, cos θ, sin θ·sin φ)`. The two polar caps are
    /// triangles; the other bands are quads.
    ///
    /// | | Count |
    /// |---|---|
    /// | vertices | `2 + (lat − 1)·lon` |
    /// | faces | `lat·lon` (`2·lon` triangles, the rest quads) |
    /// | edges | `lon·(2·lat − 1)` |
    ///
    /// # Arguments
    ///
    /// * `lat` — number of bands from pole to pole (at least 2). 8–16 looks
    ///   good shaded.
    /// * `lon` — number of segments round the equator (at least 3); about
    ///   twice `lat` gives roughly square faces.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Mesh;
    /// let m = Mesh::sphere(6, 8);
    /// assert_eq!((m.vertices.len(), m.faces.len(), m.edges().len()), (42, 48, 88));
    /// assert!(m.vertices.iter().all(|v| (v.length() - 1.0).abs() < 1e-12));
    /// ```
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

    /// A torus (doughnut) round the y axis: ring radius `big_r`, tube radius
    /// `r`, made of quads.
    ///
    /// The torus lies flat in the xz plane with its hole on the y axis, so
    /// the default camera sees it **edge-on**: rotate it about x (say
    /// `.rotated(60.0, 0.0, 0.0)`) to look into the hole. Vertex `(i, j)` is
    /// at angle `u = 360°·i/ring_steps` round the ring and `w =
    /// 360°·j/tube_steps` round the tube:
    /// `((R + r·cos w)·cos u, r·sin w, (R + r·cos w)·sin u)`.
    /// It spans `±(R + r)` in x and z and `±r` in y.
    ///
    /// | | Count (with `n = ring_steps`, `m = tube_steps`) |
    /// |---|---|
    /// | vertices | `n·m` |
    /// | faces | `n·m` quads |
    /// | edges | `2·n·m` |
    ///
    /// Faces are oriented to point away from the tube's centre line. The
    /// torus is not convex, so draw it with [`Screen::solid`] or
    /// [`Screen::hidden_line`], not [`Screen::wireframe_hidden`].
    ///
    /// # Arguments
    ///
    /// * `big_r` — distance from the centre of the hole to the centre of the
    ///   tube.
    /// * `r` — radius of the tube; keep it below `big_r` for a proper hole.
    /// * `ring_steps` — segments round the ring (at least 3); 24–48 typical.
    /// * `tube_steps` — segments round the tube (at least 3); about half
    ///   `ring_steps`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Camera, Mesh};
    /// use pixel_art::Screen;
    ///
    /// let t = Mesh::torus(1.0, 0.4, 12, 6);
    /// assert_eq!((t.vertices.len(), t.faces.len(), t.edges().len()), (72, 72, 144));
    ///
    /// let mut s = Screen::new(0);
    /// let torus = Mesh::torus(1.0, 0.42, 40, 20).rotated(58.0, 0.0, 18.0);
    /// s.hidden_line(&torus, &Camera { scale: 360.0, ..Camera::default() });
    /// ```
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
    ///
    /// The x range is cut into `nx` cells and the z range into `nz`; `f` is
    /// evaluated at every grid point and becomes the height (y). The result
    /// has [`two_sided`](Mesh::two_sided) set, so its underside is drawn
    /// and lit when visible. Faces wind so their normals point up (+y) for
    /// increasing ranges. Unlike [`Screen::surface`], non-finite heights
    /// are not replaced, so `f` should return finite values.
    ///
    /// | | Count |
    /// |---|---|
    /// | vertices | `(nx + 1)·(nz + 1)` |
    /// | faces | `nx·nz` quads |
    /// | edges | `nx·(nz + 1) + nz·(nx + 1)` |
    ///
    /// Vertices are stored row by row: vertex `i·(nx + 1) + j` is at z step
    /// `i` and x step `j`.
    ///
    /// The mesh is in your data units: scale it to about ±1 (or set the
    /// camera's `scale`) to fit the default [`Camera`].
    ///
    /// # Arguments
    ///
    /// * `f` — height as a function of `(x, z)`.
    /// * `x_range`, `z_range` — the area covered, as `(start, end)`.
    /// * `nx`, `nz` — number of cells along x and z (each at least 1);
    ///   16–40 is typical.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Camera, Mesh, Vec3};
    /// use pixel_art::Screen;
    ///
    /// let m = Mesh::surface(|x, z| x * z, (-1.0, 1.0), (-1.0, 1.0), 4, 3);
    /// assert_eq!((m.vertices.len(), m.faces.len(), m.edges().len()), (20, 12, 31));
    /// assert!(m.two_sided);
    ///
    /// // A ripple, tilted towards the viewer and shaded.
    /// let ripple = Mesh::surface(|x, z| 0.3 * (3.0 * x).sin() * (3.0 * z).cos(),
    ///                            (-1.5, 1.5), (-1.5, 1.5), 24, 24)
    ///     .rotated(30.0, 20.0, 0.0);
    /// let mut s = Screen::new(1);
    /// s.solid(&ripple, &Camera::default(), &[1, 2, 3], Vec3::new(-1.0, 1.0, 1.0));
    /// ```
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

    /// Faces from every triangle of vertices whose three sides all have the
    /// shortest vertex-to-vertex distance (works for the deltahedral
    /// Platonic solids: tetrahedron, octahedron, icosahedron), oriented
    /// outwards.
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

    /// The average of a face's vertices.
    fn centroid(&self, f: &[usize]) -> Vec3 {
        f.iter().fold(Vec3::default(), |a, &i| a + self.vertices[i]) * (1.0 / f.len() as f64)
    }

    /// The normal of a face by Newell's method: perpendicular to the face,
    /// pointing out of its front, **not** normalised.
    ///
    /// `f` is a face: a list of indices into
    /// [`vertices`](Mesh::vertices), such as `&mesh.faces[k]`. For each edge
    /// from vertex `a` to the next vertex `b` it sums
    ///
    /// ```text
    /// n.x += (a.y − b.y)·(a.z + b.z)
    /// n.y += (a.z − b.z)·(a.x + b.x)
    /// n.z += (a.x − b.x)·(a.y + b.y)
    /// ```
    ///
    /// The direction follows the right-hand rule: it points towards the
    /// side from which the vertices run anticlockwise. For a flat polygon
    /// its length is twice the polygon's area. Newell's method is robust for
    /// polygons with many sides, concave ones and slightly non-flat ones.
    /// Call [`normalized`](Vec3::normalized) for a unit normal.
    ///
    /// # Panics
    ///
    /// If an index in `f` is out of range for the vertex list.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// // A triangle running anticlockwise as seen from +z (the viewer).
    /// let m = Mesh::new(
    ///     vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)],
    ///     vec![vec![0, 1, 2]],
    /// );
    /// assert_eq!(m.face_normal(&m.faces[0]), Vec3::new(0.0, 0.0, 1.0));   // length 2 × area 0.5
    /// assert_eq!(m.face_normal(&[2, 1, 0]), Vec3::new(0.0, 0.0, -1.0));   // reversed: faces away
    /// ```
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

    /// Make every face wind anticlockwise from outside, by reversing faces
    /// whose normal points against a given outward direction.
    ///
    /// For each face, `outward` is called with the face's centroid (the
    /// average of its vertices) and should return any vector pointing out
    /// of the mesh at that place; its length does not matter. If the face's
    /// [`face_normal`](Mesh::face_normal) has a negative dot product with
    /// it, the face's vertex order is reversed. A face exactly side-on to
    /// the given direction is left alone. Vertices are not changed.
    ///
    /// Useful outward functions:
    ///
    /// * a convex solid centred on `p`: `|c| c - p`;
    /// * a torus or tube: away from the nearest point on its centre line;
    /// * an open surface that should face up: `|_| Vec3::new(0.0, 1.0, 0.0)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// // One triangle wound the wrong way for a viewer on +z.
    /// let mut m = Mesh::new(
    ///     vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)],
    ///     vec![vec![0, 1, 2]],
    /// );
    /// assert!(m.face_normal(&m.faces[0]).z < 0.0);
    /// m.orient(|_| Vec3::new(0.0, 0.0, 1.0));     // "outside" is towards the viewer
    /// assert_eq!(m.faces[0], vec![2, 1, 0]);
    /// assert!(m.face_normal(&m.faces[0]).z > 0.0);
    /// ```
    pub fn orient(&mut self, outward: impl Fn(Vec3) -> Vec3) {
        for i in 0..self.faces.len() {
            let f = self.faces[i].clone();
            let c = self.centroid(&f);
            if self.face_normal(&f).dot(outward(c)) < 0.0 {
                self.faces[i].reverse();
            }
        }
    }

    /// [`orient`](Mesh::orient) for a convex solid: outward is away from
    /// the average of all the vertices.
    fn oriented_convex(mut self) -> Mesh {
        let centre = self.vertices.iter().fold(Vec3::default(), |a, &v| a + v) * (1.0 / self.vertices.len().max(1) as f64);
        self.orient(|c| c - centre);
        self
    }

    /// The unique edges of all faces, as vertex index pairs `(a, b)` with
    /// `a < b`, sorted.
    ///
    /// Each side of each face (including the side closing it, from the
    /// last vertex back to the first) is an edge; an edge shared by two
    /// faces is listed once. This is what [`Screen::wireframe`] draws.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::Mesh;
    /// let e = Mesh::tetrahedron().edges();
    /// assert_eq!(e, vec![(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]);
    /// ```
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

    /// A copy of the mesh with `f` applied to every vertex; faces and
    /// [`two_sided`](Mesh::two_sided) are kept.
    ///
    /// Use it for any deformation: stretching, twisting, bending. A
    /// transformation that mirrors the mesh (an odd number of negative
    /// axis scales) reverses every face's winding, turning the mesh inside
    /// out; call [`orient`](Mesh::orient) afterwards to fix it.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// // Squash a sphere into an ellipsoid twice as wide as it is tall.
    /// let egg = Mesh::sphere(8, 16).transformed(|v| Vec3::new(v.x * 2.0, v.y, v.z * 2.0));
    /// assert_eq!(egg.vertices[0], Vec3::new(0.0, 1.0, 0.0));   // the north pole stays put
    /// ```
    pub fn transformed(&self, f: impl Fn(Vec3) -> Vec3) -> Mesh {
        Mesh { vertices: self.vertices.iter().map(|&v| f(v)).collect(), faces: self.faces.clone(), two_sided: self.two_sided }
    }

    /// A copy rotated about the world x axis, then y, then z, by angles in
    /// **degrees**, about the origin.
    ///
    /// Each vertex becomes `v.rotate_x(rx).rotate_y(ry).rotate_z(rz)` (see
    /// [`Vec3::rotate_x`] for the directions), so the rotation matrix is
    /// `Rz·Ry·Rx`. Order matters: `rotated(90, 90, 0)` differs from
    /// `rotated(0, 90, 0).rotated(90, 0, 0)`. For a typical "three-quarter"
    /// view of a solid try `rotated(20.0, 30.0, 0.0)`: tip the top towards
    /// the viewer, then turn the front to the right. Rotate before
    /// [`translated`](Mesh::translated) to spin an object about its own
    /// centre.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// let m = Mesh::new(vec![Vec3::new(1.0, 0.0, 0.0)], vec![]).rotated(0.0, 0.0, 90.0);
    /// let v = m.vertices[0];
    /// assert!(v.x.abs() < 1e-12 && (v.y - 1.0).abs() < 1e-12);   // +x turned to +y
    /// ```
    pub fn rotated(&self, rx: f64, ry: f64, rz: f64) -> Mesh {
        self.transformed(|v| v.rotate_x(rx).rotate_y(ry).rotate_z(rz))
    }

    /// A copy scaled by `k` in every direction, about the origin.
    ///
    /// A negative `k` mirrors the mesh through the origin, which turns it
    /// inside out (back-face culling then shows the inside): call
    /// [`orient`](Mesh::orient) afterwards. To make a mesh look bigger
    /// without changing it, raise the camera's `scale` instead.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// let small = Mesh::cube().scaled(0.5);
    /// assert_eq!(small.vertices[7], Vec3::new(0.5, 0.5, 0.5));
    /// ```
    pub fn scaled(&self, k: f64) -> Mesh {
        self.transformed(|v| v * k)
    }

    /// A copy moved by the offset `d`.
    ///
    /// The camera always looks at the origin, so moving a mesh along x or
    /// y shifts it on screen (by `scale` logical units per unit at z = 0),
    /// and moving it along +z brings it nearer, making it look bigger in
    /// perspective. Lighting and back-face culling use the moved position.
    /// To place several objects side by side it is often simpler to give
    /// each its own [`Camera::centre`].
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Mesh, Vec3};
    /// let m = Mesh::cube().translated(Vec3::new(2.0, 0.0, 0.0));
    /// assert_eq!(m.vertices[0], Vec3::new(1.0, -1.0, -1.0));
    /// ```
    pub fn translated(&self, d: Vec3) -> Mesh {
        self.transformed(|v| v + d)
    }
}

/// A simple camera on the +z axis looking at the origin, with y up.
///
/// The camera sits at `(0, 0, distance)` and looks towards −z; it cannot
/// move or turn, so rotate and move the meshes instead. It projects world
/// points onto the screen ([`project`](Camera::project)):
///
/// ```text
/// perspective:   k = scale · distance / (distance − z)
/// orthographic:  k = scale
/// screen x = centre.0 + x·k,   screen y = centre.1 + y·k
/// ```
///
/// In perspective, points in the plane `z = 0` (through the origin) are
/// drawn at exactly `scale` logical units per world unit; nearer points
/// (larger z) are bigger and farther ones smaller. The defaults
/// ([`Camera::default`]: distance 6, scale 300, centre `(640, 512)`,
/// perspective) show a unit-radius object about 600 logical units across in
/// the middle of the BBC screen.
///
/// # Examples
///
/// ```
/// use pixel_art::three::{Camera, Mesh};
/// use pixel_art::Screen;
///
/// // Solids in a row: one camera per solid, each with its own centre.
/// let mut s = Screen::new(2);
/// let solids = [Mesh::tetrahedron(), Mesh::octahedron(), Mesh::icosahedron()];
/// for (i, mesh) in solids.iter().enumerate() {
///     let centre = (240.0 + 400.0 * i as f64, 512.0);
///     let cam = Camera { centre, scale: 150.0, ..Camera::default() };
///     s.wireframe_hidden(&mesh.rotated(20.0, 30.0, 0.0), &cam);
/// }
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Camera {
    /// Distance from the camera to the origin, in world units (perspective
    /// only). Default 6.
    ///
    /// Smaller values exaggerate perspective (3 is dramatic, 20 almost
    /// flat). Points with `z ≥ distance − 0.001` are behind the camera and
    /// are not drawn. Keep it well above the mesh's radius.
    pub distance: f64,
    /// Logical screen units per world unit, measured in the plane `z = 0`.
    /// Default 300.
    ///
    /// A unit-radius solid is about `2·scale` logical units across. On the
    /// 1280×1024 BBC screen, 150 fits several objects side by side, 300 one
    /// large one.
    pub scale: f64,
    /// Logical screen position (relative to the graphics origin) where the
    /// world origin is drawn. Default `(640, 512)`, the middle of the BBC
    /// screen.
    pub centre: (f64, f64),
    /// `true` (the default) for perspective projection; `false` for
    /// orthographic (parallel) projection, where size does not change with
    /// depth and `distance` is ignored.
    pub perspective: bool,
}

impl Default for Camera {
    /// Distance 6, scale 300, centre `(640, 512)`, perspective: good for
    /// objects of radius about 1 centred on the origin.
    fn default() -> Camera {
        Camera { distance: 6.0, scale: 300.0, centre: (640.0, 512.0), perspective: true }
    }
}

impl Camera {
    /// Project a world point to logical screen coordinates, plus its depth.
    ///
    /// Returns `Some((sx, sy, depth))`, where `(sx, sy)` is the logical
    /// screen position (relative to the graphics origin, see [`Camera`] for
    /// the formula) and `depth` is simply the point's world `z`: larger is
    /// nearer the camera.
    ///
    /// Returns `None` in perspective mode when the point is level with or
    /// behind the camera (`distance − z ≤ 0.001`). Orthographic projection
    /// never returns `None`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::three::{Camera, Vec3};
    /// let cam = Camera::default();   // distance 6, scale 300, centre (640, 512)
    /// assert_eq!(cam.project(Vec3::new(0.0, 0.0, 0.0)), Some((640.0, 512.0, 0.0)));
    /// assert_eq!(cam.project(Vec3::new(1.0, 0.0, 0.0)), Some((940.0, 512.0, 0.0)));
    /// // Nearer is bigger: at z = 1 a unit is 300 · 6 / 5 = 360 logical units.
    /// assert_eq!(cam.project(Vec3::new(0.0, 1.0, 1.0)), Some((640.0, 872.0, 1.0)));
    /// assert_eq!(cam.project(Vec3::new(0.0, 0.0, 7.0)), None);   // behind the camera
    ///
    /// let flat = Camera { perspective: false, ..Camera::default() };
    /// assert_eq!(flat.project(Vec3::new(1.0, 1.0, 3.0)), Some((940.0, 812.0, 3.0)));
    /// ```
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

    /// The unit direction from world point `p` towards the camera: towards
    /// `(0, 0, distance)` in perspective, or straight along +z
    /// orthographically. A face is front-facing when its normal has a
    /// positive dot product with this at the face's centroid.
    fn to_eye(&self, p: Vec3) -> Vec3 {
        if self.perspective {
            (Vec3::new(0.0, 0.0, self.distance) - p).normalized()
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        }
    }
}

impl Screen {
    /// Draw every edge of a mesh as a straight line: a see-through wire
    /// model.
    ///
    /// Each edge from [`Mesh::edges`] is drawn once with [`Screen::line`],
    /// in the graphics foreground colour and `GCOL` action, clipped to the
    /// graphics window; the graphics cursor ends at the last point drawn.
    /// An edge with either end behind the camera is skipped. Nothing is
    /// hidden; for that see [`wireframe_hidden`](Screen::wireframe_hidden)
    /// and [`hidden_line`](Screen::hidden_line).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{three::{Camera, Mesh}, Screen};
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 2).wireframe(&Mesh::cube().rotated(20.0, 30.0, 0.0), &Camera::default());
    /// assert!(s.pixels().iter().any(|&c| c == 2));
    /// ```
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
    /// removal by back-face culling, exact for a single convex solid.
    ///
    /// A face is kept if its [`face_normal`](Mesh::face_normal) points
    /// towards the camera (positive dot product with the direction from
    /// its centroid to the camera). Every edge of a kept face is drawn
    /// once with [`Screen::line`], in the graphics foreground colour and
    /// action; edges with an end behind the camera are skipped. Nothing is
    /// filled, so whatever is behind the solid still shows through.
    ///
    /// For a convex solid (the Platonic solids, a sphere) that hides
    /// exactly the hidden edges. For non-convex meshes (a torus, a surface)
    /// front faces can hide one another and some hidden edges remain: use
    /// [`hidden_line`](Screen::hidden_line). A [`Mesh::two_sided`] mesh has
    /// no back faces, so every face is kept and all its edges are drawn, as
    /// with [`wireframe`](Screen::wireframe).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{three::{Camera, Mesh}, Screen};
    /// let cube = Mesh::cube().rotated(20.0, 30.0, 0.0);
    /// let cam = Camera::default();
    /// let mut all = Screen::new(1);
    /// all.wireframe(&cube, &cam);
    /// let mut front = Screen::new(1);
    /// front.wireframe_hidden(&cube, &cam);   // 9 of the 12 edges
    /// let lit = |s: &Screen| s.pixels().iter().filter(|&&c| c != 0).count();
    /// assert!(lit(&front) < lit(&all));
    /// ```
    pub fn wireframe_hidden(&mut self, mesh: &Mesh, cam: &Camera) -> &mut Self {
        let proj: Vec<Option<(f64, f64, f64)>> = mesh.vertices.iter().map(|&v| cam.project(v)).collect();
        let mut edges = Vec::new();
        for f in &mesh.faces {
            let c = f.iter().fold(Vec3::default(), |a, &i| a + mesh.vertices[i]) * (1.0 / f.len() as f64);
            if !mesh.two_sided && mesh.face_normal(f).dot(cam.to_eye(c)) <= 0.0 {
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
    ///
    /// The algorithm:
    ///
    /// 1. **Back-face culling.** Faces whose normal points away from the
    ///    camera are skipped, unless the mesh is
    ///    [`two_sided`](Mesh::two_sided), in which case they are kept and
    ///    lit as if their normal were flipped (their visible side is lit).
    ///    Faces with fewer than 3 vertices, or with a vertex behind the
    ///    camera, are skipped too.
    /// 2. **Lighting.** Each face gets one brightness from its unit normal
    ///    `n` and the unit light direction `l`:
    ///    `t = max(0, (n·l + 0.4) / 1.4)`. The 0.4 "wrap" lets faces
    ///    side-on to the light keep some brightness (`t ≈ 0.29`), so
    ///    silhouettes do not vanish into the background.
    /// 3. **Painter's algorithm.** Faces are sorted by the average z of
    ///    their vertices and filled from farthest to nearest, so nearer
    ///    faces cover farther ones.
    /// 4. **Shading.** Each face is filled (edges included) with the colour
    ///    at `t` along `ramp`, dithered between the two nearest ramp
    ///    entries with the screen's dither ([`Screen::set_dither`]). Pixels
    ///    are written with the foreground `GCOL` action and clipped to the
    ///    graphics window.
    ///
    /// Painter's-algorithm sorting can put faces in the wrong order when
    /// they intersect or overlap in depth (a long face next to small ones),
    /// and separate meshes drawn by separate calls are not sorted against
    /// each other: draw the farthest first.
    ///
    /// # Arguments
    ///
    /// * `mesh` — the mesh, faces wound anticlockwise from outside.
    /// * `cam` — the camera to project through.
    /// * `ramp` — logical colours from darkest (`ramp[0]`, faces turned
    ///   away from the light) to brightest (the last entry, faces pointing
    ///   straight at it), e.g. `&[BLACK, BLUE, CYAN, WHITE]`. An empty
    ///   ramp draws nothing.
    /// * `light` — the direction *towards* the light, in world
    ///   coordinates (x right, y up, z towards the viewer); it need not be
    ///   unit length. `Vec3::new(-1.0, 1.0, 1.0)` lights from the upper
    ///   left, in front.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{prelude::*, three::{Camera, Mesh, Vec3}};
    ///
    /// let mut s = Screen::new(2);
    /// let cam = Camera { scale: 200.0, ..Camera::default() };
    /// let ball = Mesh::sphere(10, 20).rotated(20.0, 0.0, 0.0);
    /// s.solid(&ball, &cam, &[BLUE, CYAN, WHITE], Vec3::new(-0.6, 0.8, 0.9));
    /// assert_ne!(s.pixel_at(640, 512), Some(BLACK));   // the ball covers the centre
    /// assert_eq!(s.pixel_at(10, 10), Some(BLACK));     // the corner is untouched
    /// ```
    pub fn solid(&mut self, mesh: &Mesh, cam: &Camera, ramp: &[u8], light: Vec3) -> &mut Self {
        self.solid_outlined(mesh, cam, ramp, light, None)
    }

    /// Like [`solid`](Screen::solid), also outlining each face in a
    /// colour.
    ///
    /// Faces are processed exactly as in [`solid`](Screen::solid). After
    /// each face is filled, its outline is drawn with
    /// [`polygon`](Screen::polygon) in logical colour `c` (with the current
    /// foreground `GCOL` action) if `outline` is `Some(c)`. Because nearer
    /// faces are painted later, they cover the outlines behind them, so
    /// only visible edges remain. The graphics foreground paint is restored
    /// afterwards. With `outline` set to `None` this is exactly `solid`.
    ///
    /// # Examples
    ///
    /// From the spinning icosahedron in `examples/solids.rs`:
    ///
    /// ```
    /// use pixel_art::{prelude::*, three::{Camera, Mesh, Vec3}};
    /// let mut s = Screen::new(1);
    /// s.palette(1, BLUE).palette(2, MAGENTA).palette(3, WHITE);
    /// let cam = Camera { scale: 260.0, ..Camera::default() };
    /// let m = Mesh::icosahedron().rotated(5.0, 10.0, 15.0);
    /// s.solid_outlined(&m, &cam, &[0, 1, 2, 3], Vec3::new(-0.6, 0.8, 0.9), Some(3));
    /// ```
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
    ///
    /// The algorithm: back faces are culled (unless the mesh is
    /// [`two_sided`](Mesh::two_sided)), as are faces with fewer than 3
    /// vertices or a vertex behind the camera. The rest are sorted by the
    /// average z of their vertices and, from farthest to nearest, each is
    /// filled with the graphics background paint and action (erasing any
    /// lines behind it), then outlined with [`polygon`](Screen::polygon)
    /// in the foreground colour and action.
    ///
    /// Set the background to the colour already behind the mesh (usually
    /// the screen's clear colour, logical colour 0 by default) with
    /// `gcol(0, 128 + c)` or [`bg`](Screen::bg). It has the same
    /// painter's-algorithm limits as [`solid`](Screen::solid): intersecting
    /// faces can be drawn in the wrong order.
    ///
    /// # Examples
    ///
    /// The torus from `examples/solids.rs`:
    ///
    /// ```
    /// use pixel_art::{prelude::*, three::{Camera, Mesh}};
    /// let mut s = Screen::new(0);
    /// s.palette(1, CYAN);
    /// let torus = Mesh::torus(1.0, 0.42, 40, 20).rotated(58.0, 0.0, 18.0);
    /// s.hidden_line(&torus, &Camera { scale: 360.0, ..Camera::default() });
    /// assert_eq!(s.pixel_at(640, 512), Some(0));   // looking through the hole
    /// ```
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
    ///
    /// Each point is projected with [`Camera::project`] and consecutive
    /// points are joined with [`Screen::polyline`], in the graphics
    /// foreground colour and action (shared corners plotted once, so EOR
    /// works). A point behind the camera breaks the line there; a lone
    /// visible point between breaks is not drawn. Nothing is hidden.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{three::{Camera, Vec3}, Screen};
    /// // A helix rising up the y axis, tipped 20° towards the viewer.
    /// let helix: Vec<Vec3> = (0..=400)
    ///     .map(|i| {
    ///         let t = i as f64 * 0.05;
    ///         Vec3::new(t.cos(), t / 10.0 - 1.0, t.sin()).rotate_x(20.0)
    ///     })
    ///     .collect();
    /// let mut s = Screen::new(1);
    /// s.polyline_3d(&helix, &Camera::default());
    /// assert!(s.pixels().iter().any(|&c| c != 0));
    /// ```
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
    ///
    /// Each point is projected with [`Camera::project`] and its pixel is
    /// plotted in the graphics foreground paint and action, clipped to the
    /// graphics window. Points behind the camera are skipped. The graphics
    /// cursor is not moved. Good for star fields and point clouds.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{three::{Camera, Vec3}, Rng, Screen};
    /// let mut rng = Rng::new(3);
    /// let stars: Vec<Vec3> = (0..500)
    ///     .map(|_| Vec3::new(rng.range(-2.0, 2.0), rng.range(-2.0, 2.0), rng.range(-4.0, 1.0)))
    ///     .collect();
    /// let mut s = Screen::new(1);
    /// s.points_3d(&stars, &Camera::default());
    /// assert!(s.pixels().iter().any(|&c| c != 0));
    /// ```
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
