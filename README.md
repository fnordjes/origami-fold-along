# Origami fold along

Fold 15 traditional origami models step by step. Every step plays as a 3D animation next to a classic origami diagram.

Static site: no build step, no external requests. three.js and the font are in `vendor/`.

## Run it locally

The page loads `models.json` with `fetch`, so it needs a web server; opening `index.html` directly does not work.

    python -m http.server 8000

Then open http://localhost:8000

## Host it on GitHub Pages

Push this folder to a repository, then choose **Settings > Pages > Deploy from a branch > main, / (root)**.

You can link straight to a model or a step: `#crane`, `#boat-12`.

## Change or add models

`models.json` is generated from the Python code in `engine/`:

| File | What it does |
| --- | --- |
| `engine/models.py` | The models, written as a list of folds |
| `engine/engine.py` | Folding engine: flat states, layer order (SAT solver), animation |
| `engine/pull.py` | Bending simulation for the last step of the paper boat |

    pip install -r engine/requirements.txt
    python engine/models.py            # all models
    python engine/models.py boat crane # only these

Lines starting with `!!` or `XX` in the output mean that a fold is not physically possible or could not be built.

A new model also needs a colour in `tint` in `index.html`, and a camera angle in `views` if it ends in a 3D pose.

## Third-party parts

- [three.js](https://threejs.org) r128, MIT licence (`vendor/three-LICENSE.txt`)
- Zen Kaku Gothic New, SIL Open Font License (`vendor/fonts/LICENSE.txt`)

## Licence

[MIT](LICENSE). The third-party parts above keep their own licences.
