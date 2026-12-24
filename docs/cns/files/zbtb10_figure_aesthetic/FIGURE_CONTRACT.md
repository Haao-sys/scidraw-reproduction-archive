# Figure aesthetic reconstruction contract

- Purpose: reproduce the provided figure's visual grammar and fixed A–J composition. This is a design demonstration and makes no new biological claim.
- Backend: Python / Matplotlib, continuing the existing figure-reconstruction workflow in this workspace.
- Archetype: asymmetric mixed-modality figure; B and C are the major visual anchors.
- Canvas: 183 mm wide, original 1925:2500 aspect ratio, logical coordinates 1376 × 1787.013.
- Panel chain in the reference: A differential expression, B enrichment, C chromatin profiles, D overlap, E genome track, F enrichment validation, G–H reporter activity, I promoter mutations, J immunoblot.
- Fidelity: retain panel bounds, axis ranges, order, group/color semantics, morphology and density. Retain reference labels as design content; they are not recomputed statistics.
- Data: new reproducible demonstration data for quantitative panels; all statistical annotations are reference display annotations. No inference tests are performed.
- Image integrity: J may use an unaltered rectangular crop of the supplied figure's blot image, with crop coordinates and source recorded. It is an illustrative reference asset, not newly obtained evidence. No synthetic blot generation or local contrast enhancement.
- Deliverables: fixed-canvas PDF/SVG, 600 dpi PNG/TIFF, preview, Python source, demonstration data, palette and layout notes, QA report, Tavotto handoff.
- Typography: Arial, editable vector text; black outlined markers, left/bottom axes; source heatmap palette preserved for this style-matching task.
- Scope: this package is a visual reproduction template. Real experimental raw data and analysis methods are required before use in a manuscript.
