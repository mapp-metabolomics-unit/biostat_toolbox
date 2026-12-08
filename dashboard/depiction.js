const structureDepiction = (() => {
  'use strict';
  const encoder = new TextEncoder();
  const buffer = new Uint8Array(5001);

  function usableSmiles(value) {
    const smiles = String(value ?? '').trim();
    if (!smiles || smiles.length > 5000 || ['na','null','none'].includes(smiles.toLowerCase())) return '';
    const result = encoder.encodeInto(smiles, buffer);
    return result.read === smiles.length && result.written <= 5000 ? smiles : '';
  }

  function depictionUrl(smiles, width, height) {
    return 'https://api.naturalproducts.net/latest/depict/2D?smiles=' +
      encodeURIComponent(smiles) + '&toolkit=rdkit&width=' + width + '&height=' + height;
  }

  return {usableSmiles, depictionUrl};
})();
