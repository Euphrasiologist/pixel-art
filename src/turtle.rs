//! Turtle graphics (as in BBC Logo) and Lindenmayer systems (L-systems).
//!
//! # The turtle
//!
//! A [`Turtle`] has a position, a heading and a pen. Positions are logical
//! coordinates relative to the graphics origin (1280×1024 with y up in the
//! BBC modes), distances are logical units and angles are **degrees**. The
//! heading is measured anticlockwise from east, like a maths angle:
//! 0 = right, 90 = up (the starting heading), 180 = left, 270 = down.
//! [`left`](Turtle::left) turns anticlockwise and [`right`](Turtle::right)
//! clockwise, as in Logo. (Logo itself numbers `HEADING` clockwise from
//! north, so only the heading numbers differ.)
//!
//! Lines are drawn with [`Screen::line`] in the graphics foreground colour
//! and `GCOL` action. [`push`](Turtle::push) and [`pop`](Turtle::pop) save
//! and restore the position and heading on a stack, for branching
//! drawings. The turtle does not own a screen: each drawing method borrows
//! one.
//!
//! ```
//! use pixel_art::{turtle::Turtle, Screen};
//!
//! let mut s = Screen::new(1);
//! let mut t = Turtle::new(500, 300);       // facing up, pen down
//! for _ in 0..5 {                          // a five-pointed star
//!     t.forward(&mut s, 400.0).right(144.0);
//! }
//! assert!((t.x - 500.0).abs() < 1e-9 && (t.y - 300.0).abs() < 1e-9);   // back at the start
//! ```
//!
//! # L-systems
//!
//! An [`LSystem`] is a string-rewriting system. Start from an *axiom* and,
//! `n` times over, replace every character that has a rule by its
//! replacement, all at once ([`LSystem::expand`]). The result is read as
//! turtle commands, one step per drawing command:
//!
//! | Symbol | Meaning when drawn |
//! |---|---|
//! | `F`, `G`, `A`, `B` | move forward one step, drawing |
//! | `f` | move forward one step without drawing |
//! | `+` | turn left (anticlockwise) by the angle |
//! | `-` | turn right (clockwise) by the angle |
//! | `\|` | turn round (180°) |
//! | `[` | push the position and heading onto a stack |
//! | `]` | pop them again (ignored if the stack is empty) |
//! | anything else | ignored: `X`, `Y`, `C`, spaces... can steer the rewriting |
//!
//! Draw the commands with [`Screen::lsystem`], which scales the drawing to
//! fit a rectangle, or get the paths in turtle space with [`trace`].
//!
//! | Preset | Curve | Angle | Good `n` | Segments |
//! |---|---|---|---|---|
//! | [`LSystem::koch`] | Koch snowflake | 60° | 3–5 | `3·4ⁿ` (768 at `n = 4`) |
//! | [`LSystem::dragon`] | Heighway dragon | 90° | 10–14 | `2ⁿ` (4,096 at `n = 12`) |
//! | [`LSystem::sierpinski`] | Sierpiński arrowhead | 60° | 5–8 | `3ⁿ` (729 at `n = 6`) |
//! | [`LSystem::hilbert`] | Hilbert curve | 90° | 4–7 | `4ⁿ − 1` (1,023 at `n = 5`) |
//! | [`LSystem::gosper`] | Gosper curve (flowsnake) | 60° | 3–5 | `7ⁿ` (2,401 at `n = 4`) |
//! | [`LSystem::plant`] | fractal plant | 25° | 4–7 | 6,048 at `n = 6` |
//! | [`LSystem::bush`] | bushy tree | 22.5° | 3–5 | `8ⁿ` (4,096 at `n = 4`) |
//!
//! ```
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
/// Position is in logical coordinates relative to the graphics origin and
/// distances are logical units (1280×1024 across the BBC screen). The
/// movement methods take the screen to draw on; turning and pen changes do
/// not need it. All methods return `&mut Self`, so calls chain.
///
/// | Method | Logo | Effect |
/// |---|---|---|
/// | [`forward`](Turtle::forward) | `FD` | move along the heading, drawing if the pen is down |
/// | [`back`](Turtle::back) | `BK` | move backwards |
/// | [`left`](Turtle::left) | `LT` | turn anticlockwise |
/// | [`right`](Turtle::right) | `RT` | turn clockwise |
/// | [`pen_up`](Turtle::pen_up) | `PU` | stop drawing |
/// | [`pen_down`](Turtle::pen_down()) | `PD` | start drawing again |
/// | [`goto`](Turtle::goto) | `SETPOS` | jump, never drawing |
/// | [`push`](Turtle::push) / [`pop`](Turtle::pop) | | save / restore position and heading |
///
/// # Examples
///
/// ```
/// use pixel_art::{turtle::Turtle, Screen};
///
/// // A square spiral.
/// let mut s = Screen::new(1);
/// let mut t = Turtle::new(640, 512);
/// for i in 1..40 {
///     t.forward(&mut s, i as f64 * 10.0).left(90.0);
/// }
///
/// // A simple recursive tree using push/pop.
/// fn tree(t: &mut Turtle, s: &mut Screen, len: f64) {
///     if len < 10.0 {
///         return;
///     }
///     t.forward(s, len);
///     t.push().left(25.0);
///     tree(t, s, len * 0.7);
///     t.pop().push().right(25.0);
///     tree(t, s, len * 0.7);
///     t.pop();
/// }
/// let mut s = Screen::new(1);
/// let mut t = Turtle::new(640, 0);
/// tree(&mut t, &mut s, 250.0);
/// ```
#[derive(Clone, Debug)]
pub struct Turtle {
    /// Horizontal position, in logical coordinates relative to the
    /// graphics origin.
    pub x: f64,
    /// Vertical position, in logical coordinates relative to the graphics
    /// origin (y up).
    pub y: f64,
    /// Heading in degrees, anticlockwise from east: 0 = right, 90 = up,
    /// 180 = left, 270 = down. Not wrapped, so after turning it may be
    /// negative or over 360.
    pub heading: f64,
    /// Whether moving draws a line (`true` when the pen is down). Change it
    /// with [`pen_up`](Turtle::pen_up) and [`pen_down`](Turtle::pen_down())
    /// or directly.
    pub pen_down: bool,
    /// Saved `(x, y, heading)` triples for [`push`](Turtle::push) and
    /// [`pop`](Turtle::pop).
    stack: Vec<(f64, f64, f64)>,
}

impl Turtle {
    /// A turtle at `(x, y)` facing up (heading 90), with the pen down and
    /// an empty stack.
    ///
    /// `x` and `y` are logical coordinates relative to the graphics origin,
    /// of any number type.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::Turtle;
    /// let t = Turtle::new(640, 100);
    /// assert_eq!((t.x, t.y, t.heading, t.pen_down), (640.0, 100.0, 90.0, true));
    /// ```
    pub fn new(x: impl Coord, y: impl Coord) -> Turtle {
        Turtle { x: x.f(), y: y.f(), heading: 90.0, pen_down: true, stack: Vec::new() }
    }

    /// Move forward `d` logical units along the heading, drawing a line on
    /// `s` if the pen is down.
    ///
    /// The new position is `(x + d·cos(heading), y + d·sin(heading))`. A
    /// negative `d` moves backwards. The line is drawn with
    /// [`Screen::line`] in the graphics foreground colour and `GCOL`
    /// action, clipped to the graphics window; the turtle's position itself
    /// may go anywhere.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::Turtle, Screen};
    /// let mut s = Screen::new(1);
    /// let mut t = Turtle::new(640, 100);
    /// t.forward(&mut s, 300.0);                   // straight up
    /// assert!((t.y - 400.0).abs() < 1e-9);
    /// assert_eq!(s.pixel_at(640, 250), Some(3));  // the line it drew
    /// ```
    pub fn forward(&mut self, s: &mut Screen, d: f64) -> &mut Self {
        let (nx, ny) = (self.x + d * self.heading.to_radians().cos(), self.y + d * self.heading.to_radians().sin());
        if self.pen_down {
            s.line(self.x, self.y, nx, ny);
        }
        self.x = nx;
        self.y = ny;
        self
    }

    /// Move backwards `d` logical units (opposite to the heading, which is
    /// unchanged), drawing if the pen is down. Same as `forward(s, -d)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::Turtle, Screen};
    /// let mut s = Screen::new(1);
    /// let mut t = Turtle::new(640, 500);
    /// t.back(&mut s, 200.0);                      // facing up, so it moves down
    /// assert!((t.y - 300.0).abs() < 1e-9 && t.heading == 90.0);
    /// ```
    pub fn back(&mut self, s: &mut Screen, d: f64) -> &mut Self {
        self.forward(s, -d)
    }

    /// Turn left (anticlockwise) by `deg` **degrees**: adds `deg` to the
    /// heading. A negative angle turns right.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::Turtle;
    /// let mut t = Turtle::new(0, 0);     // heading 90: up
    /// t.left(90.0);                      // now facing left
    /// assert_eq!(t.heading, 180.0);
    /// ```
    pub fn left(&mut self, deg: f64) -> &mut Self {
        self.heading += deg;
        self
    }

    /// Turn right (clockwise) by `deg` **degrees**: subtracts `deg` from
    /// the heading. A negative angle turns left.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::Turtle;
    /// let mut t = Turtle::new(0, 0);     // heading 90: up
    /// t.right(90.0);                     // now facing right (east)
    /// assert_eq!(t.heading, 0.0);
    /// ```
    pub fn right(&mut self, deg: f64) -> &mut Self {
        self.heading -= deg;
        self
    }

    /// Lift the pen: later moves do not draw until
    /// [`pen_down`](Turtle::pen_down()).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::Turtle, Screen};
    /// let mut s = Screen::new(1);
    /// let mut t = Turtle::new(640, 100);
    /// t.pen_up().forward(&mut s, 300.0);
    /// assert!(s.pixels().iter().all(|&c| c == 0));   // nothing drawn
    /// ```
    pub fn pen_up(&mut self) -> &mut Self {
        self.pen_down = false;
        self
    }

    /// Lower the pen: later moves draw lines again (the default).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::Turtle, Screen};
    /// // A dashed line: alternate pen down and up.
    /// let mut s = Screen::new(1);
    /// let mut t = Turtle::new(100, 512);
    /// t.right(90.0);                              // face east
    /// for _ in 0..10 {
    ///     t.pen_down().forward(&mut s, 50.0).pen_up().forward(&mut s, 50.0);
    /// }
    /// assert!(!t.pen_down && (t.x - 1100.0).abs() < 1e-9);
    /// ```
    pub fn pen_down(&mut self) -> &mut Self {
        self.pen_down = true;
        self
    }

    /// Jump to `(x, y)` (logical coordinates relative to the graphics
    /// origin) without drawing, even if the pen is down. The heading is
    /// unchanged.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::Turtle, Screen};
    /// let mut s = Screen::new(1);
    /// let mut t = Turtle::new(0, 0);
    /// t.goto(640, 512);
    /// assert_eq!((t.x, t.y), (640.0, 512.0));
    /// assert!(s.pixels().iter().all(|&c| c == 0));
    /// ```
    pub fn goto(&mut self, x: impl Coord, y: impl Coord) -> &mut Self {
        self.x = x.f();
        self.y = y.f();
        self
    }

    /// Save the position and heading on the turtle's stack, to come back
    /// to with [`pop`](Turtle::pop).
    ///
    /// Pushes nest, like brackets: the last one pushed is the first one
    /// popped. The pen state is not saved. This is the `[` of an
    /// L-system.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::Turtle, Screen};
    /// let mut s = Screen::new(1);
    /// let mut t = Turtle::new(640, 0);
    /// t.forward(&mut s, 300.0);
    /// t.push().left(30.0).forward(&mut s, 150.0).pop();    // a branch, then back
    /// t.push().right(30.0).forward(&mut s, 150.0).pop();   // another
    /// assert!((t.y - 300.0).abs() < 1e-9 && t.heading == 90.0);
    /// ```
    pub fn push(&mut self) -> &mut Self {
        self.stack.push((self.x, self.y, self.heading));
        self
    }

    /// Restore the position and heading saved by the most recent
    /// [`push`](Turtle::push), without drawing, and remove it from the
    /// stack. Does nothing if the stack is empty. The pen state is
    /// unchanged. This is the `]` of an L-system.
    pub fn pop(&mut self) -> &mut Self {
        if let Some((x, y, h)) = self.stack.pop() {
            self.x = x;
            self.y = y;
            self.heading = h;
        }
        self
    }
}

/// A Lindenmayer system (L-system): an axiom and rewriting rules, whose
/// expansion is drawn as turtle commands.
///
/// [`expand`](LSystem::expand) rewrites the axiom `n` times, replacing
/// every character that has a rule by the rule's replacement, all
/// characters at once; characters without a rule are copied unchanged.
/// The resulting string is drawn with [`Screen::lsystem`] (or traced with
/// [`trace`]), which reads these commands:
///
/// | Symbol | Meaning when drawn |
/// |---|---|
/// | `F`, `G`, `A`, `B` | move forward one step, drawing |
/// | `f` | move forward one step without drawing |
/// | `+` | turn left (anticlockwise) by the angle |
/// | `-` | turn right (clockwise) by the angle |
/// | `\|` | turn round (180°) |
/// | `[` | save the position and heading |
/// | `]` | restore the last saved position and heading (ignored if none) |
/// | anything else | ignored |
///
/// Only those four capitals draw: other letters (`X`, `Y`, `C`, `D`...)
/// do nothing when drawn, so use them as placeholders that only steer the
/// rewriting, as [`dragon`](LSystem::dragon) and
/// [`hilbert`](LSystem::hilbert) do.
///
/// # Examples
///
/// ```
/// use pixel_art::{turtle::LSystem, Screen};
///
/// // A quadratic Koch island, built from scratch.
/// let island = LSystem::new("F-F-F-F", 90.0).rule('F', "F-F+F+FF-F-F+F");
/// assert_eq!(island.expand(1), "F-F+F+FF-F-F+F-F-F+F+FF-F-F+F-F-F+F+FF-F-F+F-F-F+F+FF-F-F+F");
///
/// let mut s = Screen::new(1);
/// s.lsystem(&island.expand(2), island.angle, (140.0, 12.0, 1000.0, 1000.0));
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct LSystem {
    /// The starting string, generation 0.
    pub axiom: String,
    /// Rewriting rules as `(character, replacement)` pairs.
    ///
    /// If several rules have the same character, only the first one is
    /// used. Characters with no rule stay as they are.
    pub rules: Vec<(char, String)>,
    /// The turn angle the system is designed for, in degrees.
    ///
    /// For reference only: neither [`expand`](LSystem::expand) nor
    /// [`Screen::lsystem`] reads it, so pass it on yourself
    /// (`s.lsystem(&sys.expand(5), sys.angle, rect)`). Other angles give
    /// interesting variations.
    pub angle: f64,
}

impl LSystem {
    /// A system with an axiom and a turn angle (degrees), and no rules
    /// yet; add rules with [`rule`](LSystem::rule).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// let sys = LSystem::new("F", 90.0);
    /// assert_eq!(sys.expand(3), "F");   // no rules: nothing changes
    /// ```
    pub fn new(axiom: &str, angle: f64) -> LSystem {
        LSystem { axiom: axiom.to_string(), rules: Vec::new(), angle }
    }

    /// Add a rule: on each rewrite, every `from` is replaced by `to`.
    ///
    /// Builder style: returns the system. A second rule for the same
    /// character is ignored (the first one wins).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// // Lindenmayer's original algae: A → AB, B → A.
    /// let algae = LSystem::new("A", 0.0).rule('A', "AB").rule('B', "A");
    /// assert_eq!(algae.expand(4), "ABAABABA");
    /// ```
    pub fn rule(mut self, from: char, to: &str) -> LSystem {
        self.rules.push((from, to.to_string()));
        self
    }

    /// Rewrite the axiom `n` times and return the resulting command string.
    ///
    /// Each generation replaces every character that has a rule with its
    /// replacement, in parallel; others are copied. `expand(0)` is the
    /// axiom itself.
    ///
    /// **Size cap.** Strings grow exponentially, so the output is limited to
    /// 4,000,000 bytes (characters, for ASCII rules). If a generation would
    /// be longer than that, expansion stops and the last generation that
    /// fits is returned, so you always get a whole curve, just at a lower
    /// level of detail than asked for. Each preset's docs give a sensible
    /// range of `n`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// let koch = LSystem::koch();
    /// assert_eq!(koch.expand(0), "F--F--F");
    /// assert_eq!(koch.expand(1), "F+F--F+F--F+F--F+F--F+F--F+F");
    ///
    /// // Past the cap, more rewrites change nothing.
    /// let bush = LSystem::bush();
    /// assert!(bush.expand(12).len() <= 4_000_000);
    /// assert_eq!(bush.expand(12), bush.expand(13));
    /// ```
    pub fn expand(&self, n: u32) -> String {
        const MAX_LEN: usize = 4_000_000;
        let mut s = self.axiom.clone();
        for _ in 0..n {
            let mut out = String::with_capacity((s.len() * 2).min(MAX_LEN + 64));
            for c in s.chars() {
                match self.rules.iter().find(|(k, _)| *k == c) {
                    Some((_, r)) => out.push_str(r),
                    None => out.push(c),
                }
                if out.len() > MAX_LEN {
                    // Too long: keep the last whole generation.
                    return s;
                }
            }
            if out == s {
                break; // no rule applies any more
            }
            s = out;
        }
        s
    }

    /// The Koch snowflake: angle 60°, axiom `F--F--F`, rule
    /// `F → F+F--F+F`.
    ///
    /// The axiom is a triangle; each rewrite replaces every side with four
    /// sides a third as long, with a bump outwards. After `n` rewrites
    /// there are `3·4ⁿ` segments: 3–5 is plenty for a BBC screen (`n = 5`
    /// gives 3,072). The string stays under the size cap up to `n = 9`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::LSystem, Screen};
    /// let k = LSystem::koch();
    /// assert_eq!(k.angle, 60.0);
    /// assert_eq!(k.expand(4).matches('F').count(), 768);
    ///
    /// let mut s = Screen::new(1);
    /// s.lsystem(&k.expand(4), k.angle, (240.0, 120.0, 800.0, 800.0));
    /// ```
    pub fn koch() -> LSystem {
        LSystem::new("F--F--F", 60.0).rule('F', "F+F--F+F")
    }

    /// The Heighway dragon: angle 90°, axiom `FX`, rules `X → X+YF+` and
    /// `Y → -FX-Y`.
    ///
    /// The curve you get by folding a strip of paper in half `n` times and
    /// opening every fold to a right angle. `X` and `Y` only steer the
    /// rewriting and draw nothing. After `n` rewrites there are `2ⁿ`
    /// segments: 10–14 looks good (`n = 12` gives 4,096), and the string
    /// stays under the size cap up to `n = 19`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// assert_eq!(LSystem::dragon().expand(10).matches('F').count(), 1024);
    /// ```
    pub fn dragon() -> LSystem {
        LSystem::new("FX", 90.0).rule('X', "X+YF+").rule('Y', "-FX-Y")
    }

    /// The Sierpiński arrowhead curve: angle 60°, axiom `A`, rules
    /// `A → B-A-B` and `B → A+B+A`.
    ///
    /// A single unbroken path that fills out the Sierpiński triangle (`A`
    /// and `B` both draw). After `n` rewrites there are `3ⁿ` segments: 5–8
    /// is good (`n = 6` gives 729, `n = 8` 6,561). Odd and even `n` give
    /// the triangle in different orientations.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::{trace, LSystem};
    /// let cmds = LSystem::sierpinski().expand(6);
    /// let paths = trace(&cmds, 60.0);
    /// assert_eq!(paths.len(), 1);              // one continuous path
    /// assert_eq!(paths[0].len(), 729 + 1);     // 3⁶ segments
    /// ```
    pub fn sierpinski() -> LSystem {
        LSystem::new("A", 60.0).rule('A', "B-A-B").rule('B', "A+B+A")
    }

    /// A Hilbert curve: angle 90°, axiom `X`, rules `X → +YF-XFX-FY+` and
    /// `Y → -XF+YFY+FX-`.
    ///
    /// A space-filling path through a `2ⁿ × 2ⁿ` grid. After `n` rewrites
    /// there are `4ⁿ − 1` segments: 4–7 suits a BBC screen (`n = 5` gives
    /// 1,023; `n = 7`, 16,383). Use angle 90 and a square `rect`. The
    /// string stays under the size cap up to `n = 10`. For the same curve as
    /// a list of points see [`maths::hilbert`](crate::maths::hilbert).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// assert_eq!(LSystem::hilbert().expand(5).matches('F').count(), 1023);
    /// ```
    pub fn hilbert() -> LSystem {
        LSystem::new("X", 90.0).rule('X', "+YF-XFX-FY+").rule('Y', "-XF+YFY+FX-")
    }

    /// The Gosper curve (flowsnake): angle 60°, axiom `A`, rules
    /// `A → A-B--B+A++AA+B-` and `B → +A-BB--B-A++A+B`.
    ///
    /// A space-filling curve on the hexagonal grid that fills a fractal,
    /// snowflake-like island (`A` and `B` both draw). After `n` rewrites
    /// there are `7ⁿ` segments: 3–5 is good (`n = 4` gives 2,401; `n = 5`,
    /// 16,807). The string stays under the size cap up to `n = 7`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// let g = LSystem::gosper().expand(3);
    /// assert_eq!(g.chars().filter(|&c| c == 'A' || c == 'B').count(), 343);
    /// ```
    pub fn gosper() -> LSystem {
        LSystem::new("A", 60.0).rule('A', "A-B--B+A++AA+B-").rule('B', "+A-BB--B-A++A+B")
    }

    /// A branching plant: angle 25°, axiom `X`, rules
    /// `X → F+[[X]-X]-F[-FX]+X` and `F → FF`.
    ///
    /// The classic fractal plant (from *The Algorithmic Beauty of
    /// Plants*): a stem that leans and forks into fronds. `X` marks where
    /// new growth sprouts and draws nothing; `F → FF` makes older stems
    /// grow longer. 4–7 rewrites look good (`n = 6` gives 6,048 segments,
    /// as in `examples/maths.rs`). It grows upwards from the bottom, so
    /// give it a tall `rect`. The string stays under the size cap up to
    /// `n = 9`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::LSystem, Screen};
    /// let plant = LSystem::plant();
    /// let mut s = Screen::new(1);
    /// s.gcol(0, 1).lsystem(&plant.expand(5), plant.angle, (20.0, 20.0, 600.0, 980.0));
    /// assert!(s.pixels().iter().any(|&c| c == 1));
    /// ```
    pub fn plant() -> LSystem {
        LSystem::new("X", 25.0).rule('X', "F+[[X]-X]-F[-FX]+X").rule('F', "FF")
    }

    /// A bushy tree: angle 22.5°, axiom `F`, rule `F → FF+[+F-F-F]-[-F+F+F]`.
    ///
    /// Every segment becomes a longer trunk with two side branches, giving
    /// a dense, wind-blown bush. After `n` rewrites there are `8ⁿ`
    /// segments: 3–5 is good (`n = 4` gives 4,096; `n = 5`, 32,768). The
    /// string stays under the size cap up to `n = 6`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::turtle::LSystem;
    /// assert_eq!(LSystem::bush().expand(3).matches('F').count(), 512);
    /// ```
    pub fn bush() -> LSystem {
        LSystem::new("F", 22.5).rule('F', "FF+[+F-F-F]-[-F+F+F]")
    }
}

/// Trace L-system commands with a unit step, returning the drawn paths in
/// turtle space.
///
/// The turtle starts at `(0, 0)` heading up (90°) and each drawing command
/// moves it exactly 1 unit. `angle` is the turn for `+` and `-`, in
/// **degrees**. The commands are those listed for [`LSystem`]: `F`, `G`,
/// `A` and `B` draw, `f` moves without drawing, `+`/`-` turn left/right,
/// `|` turns round, `[`/`]` push and pop, everything else is ignored.
///
/// Returns a list of paths, each a polyline of at least two points in
/// drawing order. A new path starts after every `f` and every `]` (from the
/// position moved or returned to). Moves that draw nothing produce no
/// path, so a command string without drawing commands gives an empty list.
/// Coordinates are unscaled (y up, like the screen); fit them to the
/// screen with [`fit_paths`](crate::geom::fit_paths), or use
/// [`Screen::lsystem`], which does both steps.
///
/// # Examples
///
/// ```
/// use pixel_art::turtle::trace;
/// // A unit square, a jump, then one more step.
/// let paths = trace("F+F+F+F f F", 90.0);
/// assert_eq!(paths.len(), 2);
/// assert_eq!(paths[0].len(), 5);             // 4 steps: 5 points
/// assert_eq!(paths[0][0], (0.0, 0.0));
/// let (x, y) = paths[0][1];                  // the first step goes up
/// assert!(x.abs() < 1e-12 && (y - 1.0).abs() < 1e-12);
/// assert_eq!(paths[1].len(), 2);             // the step after the jump
/// ```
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
    ///
    /// The commands are first [`trace`]d with a unit step. The bounding box
    /// of all the paths is then scaled by the same factor in x and y (so
    /// the drawing is not distorted) to fill `rect` as fully as possible,
    /// and centred in the other direction. Each path is drawn with
    /// [`Screen::polyline`] in the graphics foreground colour and `GCOL`
    /// action, clipped to the graphics window. Commands that draw nothing
    /// draw nothing.
    ///
    /// Because the drawing is fitted to the rectangle, the length of one
    /// step on screen depends on the size of the whole curve. To draw with
    /// a fixed step length, use [`Turtle`] or scale [`trace`]'s output
    /// yourself.
    ///
    /// # Arguments
    ///
    /// * `commands` — a command string, usually from
    ///   [`LSystem::expand`].
    /// * `angle` — the turn for `+` and `-`, in **degrees**; usually the
    ///   system's [`angle`](LSystem::angle).
    /// * `rect` — `(left, bottom, width, height)` in logical coordinates,
    ///   relative to the graphics origin. Note: width and height, not
    ///   right and top as in [`Viewport`](crate::maths::Viewport).
    ///
    /// # Examples
    ///
    /// ```
    /// use pixel_art::{turtle::LSystem, Screen};
    ///
    /// let mut s = Screen::new(1);                        // 4 logical units per pixel
    /// let rect = (100.0, 100.0, 400.0, 300.0);           // left, bottom, width, height
    /// s.lsystem(&LSystem::koch().expand(3), 60.0, rect);
    /// // Everything drawn lies inside the rectangle, to within a pixel.
    /// for (i, &c) in s.pixels().iter().enumerate() {
    ///     if c != 0 {
    ///         let (x, y) = s.from_pixel((i % 320) as i32, (i / 320) as i32);
    ///         assert!((96.0..=504.0).contains(&x) && (96.0..=404.0).contains(&y));
    ///     }
    /// }
    /// ```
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
