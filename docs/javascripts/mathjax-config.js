window.MathJax = {
  tex: {
    inlineMath: [["\\(", "\\)"]],
    displayMath: [["\\[", "\\]"]],
    processEscapes: true,
    processEnvironments: true,
    tags: "ams",
    macros: {
      SI: ["{#1}\\,\\mathrm{#2}", 2],
      dfdt: ["\\frac{\\partial #1}{\\partial t}", 1],
      dfdeta: ["\\frac{\\partial #1}{\\partial \\eta}", 1],
      dfdlam: ["\\frac{\\partial #1}{\\partial \\lambda}", 1],
      dfdphi: ["\\frac{\\partial #1}{\\partial \\varphi}", 1],
      acosphi: "\\frac{1}{a\\cos{\\varphi}}",
      cosphi: "\\cos{\\varphi}",
      etadot: "\\dot{\\eta}",
      etastar: "\\eta^*",
      iph: "i+\\frac{1}{2}",
      imh: "i-\\frac{1}{2}",
      jph: "j+\\frac{1}{2}",
      jmh: "j-\\frac{1}{2}",
      kph: "k+\\frac{1}{2}",
      kmh: "k-\\frac{1}{2}",
      intdeta: ["\\int_{#1}^{#2} #3 \\,\\mathrm{d}\\eta", 3]
    }
  },
  options: {
    ignoreHtmlClass: ".*|",
    processHtmlClass: "arithmatex"
  }
};