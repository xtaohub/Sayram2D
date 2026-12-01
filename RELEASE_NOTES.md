# Sayram2D v2.1.0

- Picard iteration is now the default solver (thanks to Bernhard Haas at GFZ):

```cpp
solver.solve(equation, f_old, f_out, dt);  // default Picard options
```

Pass `SolveOptions` to change them.

- The original linearized solver remains available:

```cpp
SolveOptions options;
options.mode = SolveMode::linearized;

solver.solve(equation, f_old, f_out, dt, options);
```
