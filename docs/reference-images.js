"use strict";
for (const picture of document.querySelectorAll("img.reference-image")) {
  const fallback = picture.nextElementSibling;
  const unavailable = () => {
    picture.hidden = true;
    fallback.hidden = false;
  };
  picture.addEventListener("error", unavailable, {once: true});
  if (picture.complete && !picture.naturalWidth) unavailable();
}
