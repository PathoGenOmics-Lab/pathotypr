# Libraries that ship with the app

The app draws its charts with Chart.js. It used to ask `cdn.jsdelivr.net` for it at
every start, so a computer with no connection opened the app with no charts, and the
version it got was whatever the CDN served that day. The file is here instead.

| File | What it is |
|---|---|
| `chart.umd.js` | Chart.js 4.6.4, the UMD build, exactly as published |
| `chart.js-LICENSE.md` | its licence, MIT |

It is the published file, byte for byte, and it is not edited here:

```
https://cdn.jsdelivr.net/npm/chart.js@4.6.4/dist/chart.umd.js
sha256  00b420295b61f4b3828c7fa0cce0498028597240923b3576d34242ae5a752fb4
```

To move to a newer version, download that file for the version you want, put its sha256
in the line above, and check that the charts still draw. The app loads it as a plain
script and reads `window.Chart`, so nothing else changes.
