//! Porting BBC BASIC line by line. Each block shows the original program
//! in a comment and its translation; the API mirrors BASIC's keywords
//! (MOVE, DRAW, PLOT, GCOL, VDU, COLOUR, PRINT TAB) so programs from
//! BBC Micro Bot posts translate directly.
//!
//! cargo run --release --example bbc_basic
use pixel_art::prelude::*;

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;

    // 10 MODE 1
    // 20 VDU 19,1,4,0,0,0 : VDU 19,2,6,0,0,0
    // 30 GCOL 3,1
    // 40 FOR A=0 TO 1279 STEP 16 : MOVE 640,0 : DRAW A,1023 : NEXT
    // 50 GCOL 3,2
    // 60 FOR A=0 TO 1023 STEP 16 : MOVE 0,512 : DRAW 1279,A : NEXT
    let mut s = Screen::new(1);
    vdu!(s => 19, 1, 4, 0, 0, 0);
    vdu!(s => 19, 2, 6, 0, 0, 0);
    s.gcol(3, 1);
    for a in (0..1280).step_by(16) {
        s.move_to(640, 0).draw(a, 1023);
    }
    s.gcol(3, 2);
    for a in (0..1024).step_by(16) {
        s.move_to(0, 512).draw(1279, a);
    }
    s.save_png("gallery/moire.png")?;

    // 10 MODE 2
    // 20 FOR I=0 TO 63
    // 30   GCOL 0,1+I MOD 7
    // 40   A=I*PI/32 : R=500-I*7
    // 50   MOVE 640,512 : MOVE 640+R*COS(A),512+R*SIN(A)
    // 60   PLOT 85,640+R*COS(A+0.3),512+R*SIN(A+0.3)
    // 70 NEXT
    // 80 VDU 5 : MOVE 448,1000 : GCOL 0,7 : PRINT "SPIRAL"
    let mut s = Screen::new(2);
    for i in 0..64 {
        let a = i as f64 * std::f64::consts::PI / 32.0;
        let r = 500.0 - i as f64 * 7.0;
        s.gcol(0, 1 + (i % 7) as u8);
        s.move_to(640, 512);
        s.move_to(640.0 + r * a.cos(), 512.0 + r * a.sin());
        s.plot(85, 640.0 + r * (a + 0.3).cos(), 512.0 + r * (a + 0.3).sin());
    }
    s.vdu5().move_to(448, 1000).gcol(0, 7).print("SPIRAL");
    s.save_png("gallery/spiral.png")?;

    // The Graphics Extension ROM: circles, ellipses, flood fill and ECF
    // patterns, all via PLOT codes and GCOL.
    // 10 MODE 1 : VDU 23,2,&AA,&55,&AA,&55,&AA,&55,&AA,&55  : REM ECF pattern 1
    // 20 MOVE 640,512 : PLOT 145,400,0         : REM circle outline r=400
    // 30 MOVE 640,512 : MOVE 940,512 : PLOT 197,740,700 : REM sheared ellipse
    // 40 GCOL 16,0 : PLOT 133,640,200          : REM flood fill with ECF 1
    // 50 GCOL 0,2 : MOVE 640,512 : PLOT 153,60,0 : REM filled circle r=60
    // 60 GCOL 0,1 : MOVE 640,512 : MOVE 1040,512 : PLOT 165,640,912 : REM arc
    let mut s = Screen::new(1);
    s.vdu(&[23, 2, 0xAA, 0x55, 0xAA, 0x55, 0xAA, 0x55, 0xAA, 0x55]);
    s.move_to(640, 512).plot(145, 400, 0);
    s.move_to(640, 512).move_to(940, 512).plot(197, 740, 700);
    s.gcol(16, 0).plot(133, 640, 200);
    s.gcol(0, 2).move_to(640, 512).plot(153, 60, 0);
    s.gcol(0, 1).move_to(640, 512).move_to(1040, 512).plot(165, 640, 912);
    s.colour(2).tab(1, 30).print("GXR: PLOT 145, 197, 133, 153, 165");
    s.save_png("gallery/gxr.png")?;
    Ok(())
}
