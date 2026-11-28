# Sample inputs

These are the sample files that shipped with ViaComplex V1.0 (2009). v1.0's help told users to "use them as reference to prepare your data input". They are copied here unchanged, CRLF line endings included, so the tutorial (`docs/tutorial.md`) works without the 2009 binary; they install with the package.

| File | What it is |
|---|---|
| `expression_a_b.dat` | Two-sample expression (54,613 probes; MCF7 high vs control): `stat`, `land --samp 2` |
| `expression_a.dat` | One-sample expression (the control column of the above): `land --samp 1` |
| `gfags.dat` | A gene-set (GFAG) list in symbol IDs: `stat <expr> gfags.dat` |
| `stab_network.dat` | The built-in network as a Medusa file with gene-symbol node names |
| `stab_network.net` | The same network in Pajek format |
