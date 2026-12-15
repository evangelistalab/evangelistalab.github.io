# Interactive apps

Each app lives in its own folder and is served at `evangelistalab.org/apps/<name>/`.

```
apps/
  huckel/
    index.html     the page
    *.js, *.css    everything specific to this app
```

## Adding an app

1. Make `apps/<name>/index.html`. Copy the `<head>` and `<header>` from
   `apps/huckel/index.html`: pages in this folder link to the rest of the site
   with root-relative paths (`/css/styles.css`, `/people.html`, `/js/script.js`),
   and to their own files with plain relative paths (`app.css`, `app.js`).
2. Keep the app's own code and styles in its folder. Code shared by several
   apps (for example the orbital isosurface viewer) can move to `js/apps/` once
   a second app needs it.
3. Add a card to the "Interactive tools" section of `teaching.html`, with a
   160×160 thumbnail in `img/apps/` (saved at 320×320 for sharp screens).
4. When there are four or five apps, give them their own page
   (`apps/index.html`) and link it from the nav and from Teaching.

## Testing locally

The apps use ES modules, so open them through a local server rather than as
files: run `python3 -m http.server` in the repository root and visit
`http://localhost:8000/apps/<name>/`.
