//! Turtle graphics (as in BBC Logo) and Lindenmayer systems.
//!
//! ```no_run
//! use pixel_art::prelude::*;
//! use pixel_art::turtle::LSystem;
//!
//! let mut s = Screen::new(1);
//! let curve = LSystem::dragon().expand(12);
//! s.gcol(0, 3).lsystem(&curve, 90.0, (80.0, 80.0, 1120.0, 860.0));
//! ```

use crate::screen::{Coord, Screen};

/// A Logo-style turtle that draws on a [`Screen`].
///
/// Heading is in degrees anticlockwise from east (0 = right, 90 = up).
#[derive(Clone, Debug)]
pub struct Turtle {
    /// Position (logical coordinates).
    pub x: f64,
    /// Position (logical coordinates).
    pub y: f64,
    /// Heading in degrees.
    pub heading: f64,
    /// Whether moving draws a line.
    pub pen_down: bool,
    stack: Vec<(f64, f64, f64)>,
}

impl Turtle {
    /// A turtle at `(x, y)` facing up, pen down.
    pub fn new(x: impl Coord, y: impl Coord) -> Turtle {
        Turtle { x: x.f(), y: y.f(), heading: 90.0, pen_down: true, stack: Vec::new() }
    }

    /// Move forward, drawing if the pen is down.
    pub fn forward(&mut self, s: &mut Screen, d: f64) -> &mut Self {
        let (nx, ny) = (self.x + d * self.heading.to_radians().cos(), self.y + d * self.heading.to_radians().sin());
        if self.pen_down {
            s.line(self.x, self.y, nx, ny);
        }
        self.x = nx;
        self.y = ny;
        self
    }

    /// Move backward.
    pub fn back(&mut self, s: &mut Screen, d: f64) -> &mut Self {
        self.forward(s, -d)
    }

    /// Turn left (anticlockwise) by `deg` degrees.
    pub fn left(&mut self, deg: f64) -> &mut Self {
        self.heading += deg;
        self
    }

    /// Turn right (clockwise) by `deg` degrees.
    pub fn right(&mut self, deg: f64) -> &mut Self {
        self.heading -= deg;
        self
    }

    /// Lift the pen.
    pub fn pen_up(&mut self) -> &mut Self {
        self.pen_down = false;
        self
    }

    /// Lower the pen.
    pub fn pen_down(&mut self) -> &mut Self {
        self.pen_down = true;
        self
    }

    /// Jump to a position without drawing.
    pub fn goto(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.x = x.f();
        self.y = y.f();
        self
    }

    /// Save position and heading.
    pub fn push(&mut self) -> &mut Self {
        self.stack.push((self.x, self.y, self.heading));
        self
    }

    /// Restore the last saved position and heading.
    pub fn pop(&mut self) -> &mut Self {
        if let Some((x, y, h)) = self.stack.pop() {
            self.x = x;
            self.y = y;
            self.heading = h;
        }
        self
    }
}

/// A Lindenmayer system: an axiom and rewriting rules.
///
/// When drawn, `F` and `G` (and any uppercase letter A–F, G) move forward
/// drawing, `f` moves without drawing, `+` turns left, `-` turns right,
/// `|` turns around, `[` and `]` save and restore the turtle. Other
/// characters are ignored when drawing.
#[derive(Clone, Debug, PartialEq)]
pub struct LSystem {
    /// The starting string.
    pub axiom: String,
    /// Rewriting rules.
    pub rules: Vec<(char, String)>,
    /// The turn angle the system is designed for, in degrees.
    pub angle: f64,
}

impl LSystem {
    /// A system with an axiom and turn angle, and no rules yet.
    pub fn new(axiom: &str, angle: f64) -> LSystem {
        LSystem { axiom: axiom.to_string(), rules: Vec::new(), angle }
    }

    /// Add a rule.
    pub fn rule(mut self, from: char, to: &str) -> LSystem {
        self.rules.push((from, to.to_string()));
        self
    }

    /// Rewrite `n` times. Output is capped at 4 million characters.
    pub fn expand(&self, n: u32) -> String {
        let mut s = self.axiom.clone();
        for _ in 0..n {
            let mut out = String::with_capacity(s.len() * 2);
            for c in s.chars() {
                match self.rules.iter().find(|(k, _)| *k == c) {
                    Some((_, r)) => out.push_str(r),
                    None => out.push(c),
                }
                if out.len() > 4_000_000 {
                    break;
                }
            }
            s = out;
        }
        s
    }

    /// The Koch snowflake.
    pub fn koch() -> LSystem {
        LSystem::new("F--F--F", 60.0).rule('F', "F+F--F+F")
    }

    /// The Heighway dragon.
    pub fn dragon() -> LSystem {
        LSystem::new("FX", 90.0).rule('X', "X+YF+").rule('Y', "-FX-Y")
    }

    /// The Sierpiński arrowhead curve.
    pub fn sierpinski() -> LSystem {
        LSystem::new("A", 60.0).rule('A', "B-A-B").rule('B', "A+B+A")
    }

    /// A Hilbert curve.
    pub fn hilbert() -> LSystem {
        LSystem::new("X", 90.0).rule('X', "+YF-XFX-FY+").rule('Y', "-XF+YFY+FX-")
    }

    /// The Gosper (flowsnake) curve.
    pub fn gosper() -> LSystem {
        LSystem::new("A", 60.0).rule('A', "A-B--B+A++AA+B-").rule('B', "+A-BB--B-A++A+B")
    }

    /// A branching plant.
    pub fn plant() -> LSystem {
        LSystem::new("X", 25.0).rule('X', "F+[[X]-X]-F[-FX]+X").rule('F', "FF")
    }

    /// A bushy tree.
    pub fn bush() -> LSystem {
        LSystem::new("F", 22.5).rule('F', "FF+[+F-F-F]-[-F+F+F]")
    }
}

/// Trace L-system commands with a unit step, returning drawn paths (in
/// turtle space, starting at the origin heading up).
pub fn trace(commands: &str, angle: f64) -> Vec<Vec<(f64, f64)>> {
    let (mut x, mut y, mut h) = (0.0f64, 0.0f64, 90.0f64);
    let mut stack = Vec::new();
    let mut paths: Vec<Vec<(f64, f64)>> = Vec::new();
    let mut cur: Vec<(f64, f64)> = vec![(x, y)];
    let flush = |cur: &mut Vec<(f64, f64)>, paths: &mut Vec<Vec<(f64, f64)>>, at: (f64, f64)| {
        if cur.len() > 1 {
            paths.push(std::mem::take(cur));
        }
        *cur = vec![at];
    };
    for c in commands.chars() {
        match c {
            'F' | 'G' | 'A' | 'B' => {
                x += h.to_radians().cos();
                y += h.to_radians().sin();
                cur.push((x, y));
            }
            'f' => {
                x += h.to_radians().cos();
                y += h.to_radians().sin();
                flush(&mut cur, &mut paths, (x, y));
            }
            '+' => h += angle,
            '-' => h -= angle,
            '|' => h += 180.0,
            '[' => stack.push((x, y, h)),
            ']' => {
                if let Some((nx, ny, nh)) = stack.pop() {
                    x = nx;
                    y = ny;
                    h = nh;
                    flush(&mut cur, &mut paths, (x, y));
                }
            }
            _ => {}
        }
    }
    if cur.len() > 1 {
        paths.push(cur);
    }
    paths
}

impl Screen {
    /// Draw L-system commands scaled to fit the rectangle `(left, bottom,
    /// width, height)`, keeping proportions.
    pub fn lsystem(&mut self, commands: &str, angle: f64, rect: (f64, f64, f64, f64)) -> &mut Self {
        let paths = crate::geom::fit_paths(&trace(commands, angle), rect);
        for p in &paths {
            self.polyline(p);
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn koch_expands() {
        let k = LSystem::koch().expand(1);
        assert_eq!(k, "F+F--F+F--F+F--F+F--F+F--F+F");
        let paths = trace(&k, 60.0);
        assert_eq!(paths.len(), 1);
        assert_eq!(paths[0].len(), 13);
    }
}
