document$.subscribe(() => {
  MathJax.typesetClear();
  MathJax.texReset();
  MathJax.typesetPromise();
});