# Pythagoras in water

An interactive, browser-based fluid simulation of the classic rotating water model of
Pythagoras' theorem.

A right triangle has a square on each side, and together they form one sealed container.
Water fills the square on the hypotenuse (c²). Turn the figure 180° about the green × and the
water pours straight through the triangle into the other two squares, filling a² and b²
exactly: a² + b² = c².

The triangle behaves like a sieve with no depth. Water falls through it, but can't climb
into it or stay in it, so every drop ends up in a square. Water falling straight down from c²
divides at the triangle's altitude into exactly a² and b², which is Euclid's proof.

Open `index.html` through any static web server (ES modules don't load from `file://`),
for example:

```sh
python3 -m http.server
```

then visit <http://localhost:8000>.

## What you can do

- Watch the storyboard play: triangle → squares → fill → rotate → flow.
- **Rotate 180°** (or press space) to flip it again. The water flows back into c².
- Drag the figure to turn it by hand. The water sloshes, including the rotating-frame
  (centrifugal, Coriolis and Euler) forces.
- On a phone, the phone is the apparatus: the figure stays put on the screen and the water
  falls towards the real ground, so you tilt or turn the phone to tip it. Android turns this
  on automatically. iOS asks for motion access first, so tap **Use phone tilt**.
  **Phone tilt: on/off** switches it.
- Pick a different triangle (3·4·5, 5·12·13, 8·15·17, 1·1·√2) or set any angle.
- The meters show how much water is in each square, counted from the particles.

## How it works

- `sim.js` is a 2D FLIP fluid solver (about 8,000 particles on a 0.1-unit grid) that runs in
  the body frame of the apparatus. The walls stay fixed on the grid and gravity turns instead.
  - The container walls are a signed distance field, so the tilted squares are handled exactly.
  - The triangle's sides are one-way membranes. Particles cross a side only going downhill,
    and only into a square holding less than its area's worth of water. A side is open to the
    pressure solve only while water is falling through it into empty space. Otherwise water
    seeps across it, and the receiving square's water is pushed up.
  - The pressure solve uses MIC(0)-preconditioned conjugate gradients, warm-started each step.
    Bodies of water sealed off from air (a brim-full square) are handled by removing the mean
    of the right-hand side there.
  - A position-only density correction keeps the water's area constant. The demo depends on
    that: a few percent of drift would show as a gap at the tip of a square. The water starts
    packed 2% tight, which is about what standing water settles to anyway.
- `main.js` handles the storyboard, the input and the rendering. The water surface is drawn
  by splatting particles into a density field on the CPU, thresholding it, and scaling it up
  with bilinear filtering, clipped to the container.
