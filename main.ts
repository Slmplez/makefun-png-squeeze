import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { encode } from './png.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
for(const id of readdirSync(I).sort()){
    const out=encode(readFileSync(join(I,id,'image.png')));
    mkdirSync(join(O,id),{recursive:true});
    writeFileSync(join(O,id,'image.png'),out);
}
