/*
 * accel_gpu.c: accelsearch's search on a graphics card (accelsearch -gpu).
 *
 * The card only decides where to look.  It computes every row (one f-dot,
 * and one f-dot-dot in a jerk search, over a stretch of Fourier
 * frequencies) of the same search volume, sums the same harmonics, and
 * reports the rows where some power may be above its stage's cutoff.  The
 * CPU then computes those rows again with the code of a normal search
 * (search_block()), and only that decides what is a hit.  So the
 * candidates do not depend on the card, its driver or its rounding, and
 * are the same, bit for bit, as without a card (in the standard mode:  the
 * in-memory mode of short searches rounds differently).
 *
 * For that the card must never miss a row.  Its powers are a little off
 * (single precision, and templates rounded to 16 bits), but by no more than
 * can be computed beforehand:  an output of a correlation is a dot product,
 * so its error is at most |data| x |error of the template|.  The cutoffs
 * that the card uses are lowered by that much, block by block.  See
 * block_cutoffs().
 *
 * How the card's arithmetic differs from the CPU's:
 *   - The CPU interleaves the amplitudes with zeros to get interbinned
 *     powers, and does one FFT per row.  The card correlates the amplitudes
 *     with two templates, one for the whole and one for the half bins, which
 *     takes two FFTs of half the length:  a smaller one fits into the
 *     memory of a workgroup.
 *   - Its FFTs have power-of-2 lengths.  Without a block normalization
 *     a power does not depend on the block it is computed in, so the card
 *     then uses blocks of its own (choose_uselen()).
 *   - The fundamental is never stored:  its powers are summed with the
 *     subharmonics' where the FFT leaves them.
 *
 * The interface is WebGPU (webgpu.h) as implemented by wgpu-native
 * (https://github.com/gfx-rs/wgpu-native), which runs the same shaders
 * through Vulkan or Metal, so on NVIDIA, AMD, Intel and Apple cards.  Only
 * functions of the standard header are used, except for listing the cards and
 * for the library's version.
 */
#include "accel.h"

#ifndef USE_WEBGPU

void list_gpus(void)
{
    printf("  GPUs                  (PRESTO was built without GPU support)\n");
}

long accel_gpu_search(GSList **cands, int gpunum, subharminfo **shis, accelobs *obs,
                      const double *starts, long numblocks, char **argv)
{
    printf("This PRESTO was built without GPU support (see INSTALL.md), so\n"
           "  searching on the CPU.\n\n");
    return 0;
}

#else

#include <pthread.h>
#include <signal.h>
#include <stdarg.h>
#include <stdint.h>
#include <unistd.h>
#include <gsl/gsl_randist.h>
#if __has_include(<webgpu/webgpu.h>)
#include <webgpu/webgpu.h>      /* as in wgpu-native's releases */
#else
#include <webgpu.h>             /* as in conda-forge's webgpu-headers */
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

/* These are wgpu-native's own.  (Its wgpu.h is not needed for them, and some
 * packages come with one that does not match the library.) */
extern uint32_t wgpuGetVersion(void);   /* a byte each for 29.0.1.1 */
/* options may be NULL */
extern size_t wgpuInstanceEnumerateAdapters(WGPUInstance instance,
                                            const void *options,
                                            WGPUAdapter *adapters);

/* The oldest wgpu-native with the same webgpu.h */
#define GPU_MINVERSION 29
#define GPU_MINLEN 256          /* shortest and longest FFTs there is code for */
#define GPU_MAXLEN 4096
#define GPU_NUMLENS 5
#define GPU_MAXSTAGES 6         /* up to 32 harmonics */
#define GPU_MAXSUBS (2 * ACCEL_MAXSTAGESUBS - 1)
_Static_assert(1 << (GPU_MAXSTAGES - 1) == GPU_MAXSUBS + 1, "stages and subharmonics");
/* A row's flags are 16 bits: one for each stage with a power above its
 * cutoff, and then one for each section of the row where there was one */
#define GPU_SECTIONS 8
_Static_assert(GPU_MAXSTAGES + GPU_SECTIONS <= 16, "a row's flags");
#define GPU_MAXGROUP 256        /* most blocks in one dispatch */
#define GPU_MAXGPUS 32
/* Most memory for the subharmonics' powers */
#define GPU_POWERBYTES (512UL << 20)
/* FFTs in one command buffer, so that a slow card stays responsive, and in
 * one batch, so that a fast one is not kept waiting for the CPU */
#define GPU_SUBMITFFTS 60000
#define GPU_BATCHFFTS 480000
/* Most memory for the amplitudes of a batch (there are two on the card) */
#define GPU_DATABYTES (256UL << 20)
/* Most memory for templates on their way to the card */
#define GPU_UPLOADBYTES (64UL << 20)
/* A block whose |data|^2 is not below this is left to the CPU:  the card's
 * powers could overflow, and shaders need not handle infinities and NaNs */
#define GPU_MAXSUMSQ 1e30
/* Seconds in which the card finishes nothing, not even one command buffer,
 * before it is given up */
#define GPU_TIMEOUT 60.0
/* The float rounding of a correlation (two FFTs, a product, and the FFT of
 * the template), relative to |data|, for the card's and for the CPU's.
 * An FFT of 4096 points is off by less than 1e-6 (RMS). */
#define GPU_ROUNDING 4e-6

/* One harmonic as the card computes it: the fundamental is number 0, and
 * then come 1/2, 1/4, 3/4, 1/8, ... */
typedef struct gpuharm {
    int numharm, harmnum, stage;
    subharminfo *shi;
    int offset;                 /* Fourier bins lost at each end of an FFT */
    int cpubins;                /* amplitudes in an FFT of the CPU's */
    int fftlen;
    int numrs;                  /* powers per row */
    int numrows;
    uint32_t datastart;         /* its FFTd amplitudes, in those of a block */
    uint32_t powerstart;        /* its powers, in those of a block */
    double template_error;      /* rounding of its templates, relative to |data| */
    fftwf_plan plan;            /* forward and in place */
    WGPUBuffer templates, scales;
    WGPUBindGroup bind[2];      /* one per batch in flight */
} gpuharm;

/* What the shaders get for one dispatch.  Uniform offsets are multiples of 256. */
typedef struct gpujob {
    uint32_t data, powers, numrs, offset, firstrow, firstblock, pad[2];
} gpujob;
#define GPU_JOBSTRIDE 256

typedef struct gpudispatch {
    int harm;
    int firstblock;             /* in the batch */
    uint32_t firstrow;          /* and phase: 2 x row */
    uint32_t x;                 /* workgroups: rows and phases */
    int submit;                 /* the command buffer ends here */
} gpudispatch;

/* The buffers of a batch.  One is computed while the CPU works on another. */
typedef struct gpubatch {
    WGPUBuffer data, blocks, flags, readback;
    unsigned char *all;         /* for each block: the CPU must search all rows */
    int numblocks;
    int mapped;                 /* 0 waiting, 1 done, -1 failed */
} gpubatch;

typedef struct accelgpu {
    WGPUInstance instance;
    WGPUAdapter adapter;
    WGPUDevice device;
    WGPUQueue queue;
    WGPULimits limits;
    char name[160];
    int failed;                 /* the card made an error: use the CPU */
    char message[256];
    int opened, uploaded;       /* set by on_device() and on_work_done() */
    long numdone;               /* command buffers and uploads it finished */

    accelobs *obs;
    subharminfo **shis;
    int numharms, numstages, numrows;
    int ownblocks;              /* the card's blocks need not be the CPU's */
    gpuharm harms[GPU_MAXSUBS + 1];
    int uselen;                 /* powers per row of a block of the card's */
    long numblocks;
    uint32_t datalen, powerlen; /* per block */
    uint32_t blocklen;          /* 32-bit words per block in `blocks` */
    int groupblocks, batchblocks;
    int sectionlen;             /* powers in each section of a row */
    size_t flagbytes;           /* per block: the rows', and a count */
    uint32_t numworkgroups;     /* per block */
    int numdispatches;
    gpudispatch *dispatches;
    WGPUBuffer jobs, turns, rows, powers;
    WGPUBindGroupLayout layout;
    WGPUPipelineLayout pipelayout;
    WGPUComputePipeline corrpipes[GPU_NUMLENS], fundpipe;
    gpubatch batches[2];
    fcomplex *hostdata;
    uint32_t *hostblocks;
} accelgpu;


/* ---- Small helpers ---- */

static WGPUStringView strview(const char *s)
{
    WGPUStringView v = { s, strlen(s) };
    return v;
}

static void copy_view(char *out, size_t size, WGPUStringView v)
{
    size_t len = v.data ? (v.length == WGPU_STRLEN ? strlen(v.data) : v.length) : 0;
    if (len >= size)
        len = size - 1;
    if (len)
        memcpy(out, v.data, len);
    out[len] = '\0';
}

static double seconds(void)
{
    return 1e-6 * g_get_monotonic_time();
}

static void gpu_fail(accelgpu *gpu, const char *fmt, ...)
/* Note the first thing that went wrong.  Everything the card has not yet
 * delivered is then searched on the CPU. */
{
    if (gpu->failed)
        return;
    va_list args;
    va_start(args, fmt);
    vsnprintf(gpu->message, sizeof(gpu->message), fmt, args);
    va_end(args);
    gpu->failed = 1;
}

static void wait_for(accelgpu *gpu, const int *done)
/* Until a callback has set *done, or the card failed.  A slow card may take
 * long for a batch, so what counts is when it last finished something. */
{
    double last = seconds();

    while (!*done && !gpu->failed) {
        const long numdone = gpu->numdone;
        wgpuInstanceProcessEvents(gpu->instance);
        if (*done)
            break;
        if (gpu->numdone != numdone)
            last = seconds();
        if (seconds() - last > GPU_TIMEOUT)
            gpu_fail(gpu, "the card has not answered for %.0f s", GPU_TIMEOUT);
        usleep(50);
    }
}


/* ---- Shaders ---- */

#define add g_string_append_printf

/* The FFT is a Stockham one: no bit reversal, and the output lands in order.
 * Its butterflies are written out as straight code, which is ~6x faster than
 * loops over an array on the cards tried. */

static const struct {
    int wgsize;                 /* invocations per workgroup */
    int radices[5];
} gpu_ffts[GPU_NUMLENS] = {
    /* One butterfly for each invocation (two where that would take more than 256
     * of them) was fastest on the GPU tried */
    {64, {4, 4, 4, 4, 0}},      /*  256 */
    {64, {8, 8, 8, 0, 0}},      /*  512 */
    {128, {8, 8, 4, 4, 0}},     /* 1024 */
    {256, {4, 8, 8, 8, 0}},     /* 2048 */
    {256, {8, 8, 8, 8, 0}},     /* 4096 */
};

static int len_index(int fftlen)
{
    int ii = 0;
    while ((GPU_MINLEN << ii) < fftlen)
        ii++;
    return ii;
}

static int harm_word(const accelgpu *gpu, int hh)
/* Where a subharmonic's two words are in those of a block:  see
 * prepare_block().  The cutoffs come first. */
{
    return gpu->numstages + 2 * (hh - 1);
}

static void add_dft4(GString *t, const char *in, const char *out)
/* out0..3 = the inverse DFT of in0..3 */
{
    add(t, "  let %sa = %s0 + %s2; let %sb = %s0 - %s2; let %sc = %s1 + %s3; "
        "let %sd = im(%s1 - %s3);\n", out, in, in, out, in, in, out, in, in,
        out, in, in);
    add(t, "  let %s0 = %sa + %sc; let %s1 = %sb + %sd; let %s2 = %sa - %sc; "
        "let %s3 = %sb - %sd;\n", out, out, out, out, out, out, out, out, out,
        out, out, out);
}

static void add_dft8(GString *t, const char *in, const char *out)
/* out0..7 = the inverse DFT of in0..7: 4 of length 2, then 2 of length 4 */
{
    char even[64], odd[64], evenout[64], oddout[64];

    snprintf(even, sizeof(even), "%se", out);
    snprintf(odd, sizeof(odd), "%sf", out);
    snprintf(evenout, sizeof(evenout), "%sg", out);
    snprintf(oddout, sizeof(oddout), "%sh", out);
    for (int ii = 0; ii < 4; ii++) {
        add(t, "  let %s%d = %s%d + %s%d;\n", even, ii, in, ii, in, ii + 4);
        if (ii == 0)
            add(t, "  let %s0 = %s0 - %s4;\n", odd, in, in);
        else if (ii == 2)
            add(t, "  let %s2 = im(%s2 - %s6);\n", odd, in, in);
        else
            add(t, "  let %s%d = mul(%s%d - %s%d, vec2f(%.17f, %.17f));\n", odd, ii,
                in, ii, in, ii + 4, cos(TWOPI * ii / 8), sin(TWOPI * ii / 8));
    }
    add_dft4(t, even, evenout);
    add_dft4(t, odd, oddout);
    for (int ii = 0; ii < 4; ii++)
        add(t, "  let %s%d = %s%d; let %s%d = %s%d;\n", out, 2 * ii, evenout, ii,
            out, 2 * ii + 1, oddout, ii);
}

static void add_fft(GString *t, int fftlen, const char *body)
/* The inverse FFT of data x conj(template), for invocation t of a workgroup.
 * body is the code for each output:  n is its number, and value the output. */
{
    const int *radices = gpu_ffts[len_index(fftlen)].radices;
    const int wgsize = gpu_ffts[len_index(fftlen)].wgsize;
    int done = 1;               /* product of the radices so far */

    for (int ss = 0; radices[ss]; ss++) {
        const int radix = radices[ss], last = (radices[ss + 1] == 0);
        const int count = fftlen / radix / wgsize;  /* butterflies each */
        char v[32], out[40];

        for (int bb = 0; bb < count; bb++) {
            snprintf(v, sizeof(v), "v%d_%d_", ss, bb);
            add(t, "  let %sj = t + %du;\n", v, bb * wgsize);
            if (ss) {
                add(t, "  let %sw1 = turns[(%sj %% %du) * %du];\n", v, v, done,
                    GPU_MAXLEN / (done * radix));
                for (int kk = 2; kk < radix; kk++)
                    add(t, "  let %sw%d = mul(%sw%d, %sw%d);\n", v, kk, v, kk / 2,
                        v, kk - kk / 2);
            }
            for (int kk = 0; kk < radix; kk++) {
                const int from = kk * (fftlen / radix);
                if (ss == 0)
                    add(t, "  let %s%d = mul(data[indata + %sj + %du], vec2f(1.0, -1.0) * "
                        "unpack2x16snorm(templates[intemplates + %sj + %du]));\n",
                        v, kk, v, from, v, from);
                else if (kk)
                    add(t, "  let %s%d = mul(x[%sj + %du], %sw%d);\n", v, kk, v, from, v, kk);
                else
                    add(t, "  let %s0 = x[%sj];\n", v, v);
            }
            snprintf(out, sizeof(out), "%so", v);
            if (radix == 8)
                add_dft8(t, v, out);
            else
                add_dft4(t, v, out);
        }
        if (ss)
            add(t, "  workgroupBarrier();\n");
        for (int bb = 0; bb < count; bb++) {
            snprintf(v, sizeof(v), "v%d_%d_", ss, bb);
            add(t, "  let %sto = (%sj / %du) * %du + %sj %% %du;\n", v, v, done,
                done * radix, v, done);
            for (int kk = 0; kk < radix; kk++) {
                if (last)
                    add(t, "  { let n = %sto + %du; let value = %so%d;\n%s  }\n",
                        v, kk * done, v, kk, body);
                else
                    add(t, "  x[%sto + %du] = %so%d;\n", v, kk * done, v, kk);
            }
        }
        if (!last)
            add(t, "  workgroupBarrier();\n");
        done *= radix;
    }
}

static const char *shader_head =
    "struct Job { data: u32, powers: u32, numrs: u32, offset: u32,\n"
    "  firstrow: u32, firstblock: u32, pad0: u32, pad1: u32 }\n"
    "@group(0) @binding(0) var<uniform> job: Job;\n"
    "@group(0) @binding(1) var<storage, read> data: array<vec2f>;\n"
    "@group(0) @binding(2) var<storage, read> templates: array<u32>;\n"
    "@group(0) @binding(3) var<storage, read> scales: array<f32>;\n"
    "@group(0) @binding(4) var<storage, read> turns: array<vec2f>;\n"
    "@group(0) @binding(5) var<storage, read> rows: array<u32>;\n"
    "@group(0) @binding(6) var<storage, read> blocks: array<u32>;\n"
    "@group(0) @binding(7) var<storage, read_write> powers: array<f32>;\n"
    "@group(0) @binding(8) var<storage, read_write> flags: array<atomic<u32>>;\n"
    "fn mul(a: vec2f, b: vec2f) -> vec2f {\n"
    "  return vec2f(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }\n"
    "fn im(a: vec2f) -> vec2f { return vec2f(-a.y, a.x); }\n";

static char *make_shader(accelgpu *gpu, int fftlen, int fundamental)
/* A workgroup computes one row's powers at whole (phase 0) or half (phase 1)
 * bins, for one block.  A subharmonic's go to `powers`.  The fundamental's
 * are summed with the subharmonics', and a row with a sum above a cutoff gets
 * that stage's bit, and its section's, in `flags`. */
{
    GString *t = g_string_new(shader_head), *body = g_string_new(NULL);

    add(t, "var<workgroup> x: array<vec2f, %d>;\n", fftlen);
    add(t, "@compute @workgroup_size(%d)\n"
        "fn main(@builtin(workgroup_id) id: vec3u,\n"
        "        @builtin(local_invocation_index) t: u32) {\n", gpu_ffts[len_index(fftlen)].wgsize);
    add(t, "  let rowphase = job.firstrow + id.x; let row = rowphase / 2u;\n"
        "  let phase = rowphase %% 2u; let intemplates = rowphase * %du;\n"
        "  let scale = scales[rowphase]; let block = job.firstblock + id.y;\n"
        "  let indata = job.data + block * %uu;\n", fftlen, gpu->datalen);
    add(body, "  let k = 2u * (n - job.offset) + phase;\n"
        "  if (n >= job.offset && k < job.numrs) {\n");
    if (fundamental) {
        add(t, "  var found = 0u; let b = block * %uu;\n", gpu->blocklen);
        for (int ss = 0; ss < gpu->numstages; ss++)
            add(t, "  let cut%d = bitcast<f32>(blocks[b + %du]);\n", ss, ss);
        for (int hh = 1; hh < gpu->numharms; hh++) {
            add(t, "  let rem%d = blocks[b + %du];\n", hh, harm_word(gpu, hh));
            add(t, "  let at%d = blocks[b + %du] + rows[row * %du + %du] + id.y * %uu;\n",
                hh, harm_word(gpu, hh) + 1, gpu->numharms - 1, hh - 1,
                gpu->powerlen);
        }
        add(body, "    var p = scale * dot(value, value);\n"
            "    let section = %du << (k / %du);\n"
            "    if (!(p <= cut0)) { found |= section | 1u; }\n", 1 << GPU_MAXSTAGES,
            gpu->sectionlen);
        for (int hh = 1, ss = 1; ss < gpu->numstages; ss++) {
            for (; hh < gpu->numharms && gpu->harms[hh].stage == ss; hh++) {
                /* rint(k * harmnum / numharm), halves to even, as the CPU has it */
                add(body, "    { let m = rem%d + k * %du; p += powers[at%d + "
                    "((m + %du + ((m >> %du) & 1u)) >> %du)]; }\n", hh,
                    gpu->harms[hh].harmnum, hh, (1 << (ss - 1)) - 1, ss, ss);
            }
            add(body, "    if (!(p <= cut%d)) { found |= section | %du; }\n", ss, 1 << ss);
        }
    } else {
        add(t, "  let topowers = job.powers + id.y * %uu + row * job.numrs;\n", gpu->powerlen);
        add(body, "    powers[topowers + k] = scale * dot(value, value);\n");
    }
    add(body, "  }\n");
    add_fft(t, fftlen, body->str);
    if (fundamental)
        add(t, "  if (found != 0u) {\n"
            "    atomicOr(&flags[block * %uu + row / 2u], found << (16u * (row %% 2u))); }\n",
            (uint32_t) (gpu->flagbytes / 4));
    /* Count the workgroups that got to their end, for finish_batch() */
    add(t, "  if (t == 0u) { atomicAdd(&flags[block * %uu + %uu], 1u); }\n}\n",
        (uint32_t) (gpu->flagbytes / 4), (uint32_t) (gpu->flagbytes / 4 - 1));
    g_string_free(body, TRUE);
    return g_string_free(t, FALSE);
}

#undef add


/* ---- The card ---- */

static void on_device(WGPURequestDeviceStatus status, WGPUDevice device,
                      WGPUStringView message, void *user1, void *user2)
{
    accelgpu *gpu = (accelgpu *) user1;
    char msg[200];
    copy_view(msg, sizeof(msg), message);
    if (status == WGPURequestDeviceStatus_Success && device)
        gpu->device = device;
    else
        gpu_fail(gpu, "the card could not be opened: %s", msg);
    gpu->opened = 1;
}

static void on_error(const WGPUDevice *device, WGPUErrorType type,
                     WGPUStringView message, void *user1, void *user2)
{
    char msg[200];
    copy_view(msg, sizeof(msg), message);
    gpu_fail((accelgpu *) user1, "%s", msg);
}

static void on_lost(const WGPUDevice *device, WGPUDeviceLostReason reason,
                    WGPUStringView message, void *user1, void *user2)
{
    char msg[200];
    if (reason == WGPUDeviceLostReason_Destroyed)
        return;
    copy_view(msg, sizeof(msg), message);
    gpu_fail((accelgpu *) user1, "the card was lost: %s", msg);
}

static void on_mapped(WGPUMapAsyncStatus status, WGPUStringView message,
                      void *user1, void *user2)
{
    *(int *) user1 = (status == WGPUMapAsyncStatus_Success) ? 1 : -1;
}

static void on_work_done(WGPUQueueWorkDoneStatus status, WGPUStringView message,
                         void *data, void *done)
/* The card did all that it was given before this was asked for.  (If it did
 * not, its flags tell:  see finish_batch().) */
{
    ((accelgpu *) data)->numdone++;
    if (done)
        *(int *) done = 1;
}

static int describe_gpu(WGPUAdapter adapter, char *out, size_t size)
/* Returns its WGPUAdapterType, or -1 if PRESTO should not use it */
{
    WGPUAdapterInfo info = WGPU_ADAPTER_INFO_INIT;
    char device[100] = "";
    const char *how = "unknown";
    int type = WGPUAdapterType_Unknown, usable = 1;

    if (wgpuAdapterGetInfo(adapter, &info) == WGPUStatus_Success) {
        copy_view(device, sizeof(device), info.device);
        type = info.adapterType;
        if (info.backendType == WGPUBackendType_Vulkan)
            how = "Vulkan";
        else if (info.backendType == WGPUBackendType_Metal)
            how = "Metal";
        else if (info.backendType == WGPUBackendType_OpenGL ||
                 info.backendType == WGPUBackendType_OpenGLES)
            usable = 0;         /* the same card again, and OpenGL lacks a lot */
        wgpuAdapterInfoFreeMembers(info);
    }
    snprintf(out, size, "%s (%s%s)", device, how,
             (type == WGPUAdapterType_DiscreteGPU) ? ", discrete" :
             (type == WGPUAdapterType_IntegratedGPU) ? ", integrated" :
             (type == WGPUAdapterType_CPU) ? ", software: NOT a GPU" : "");
    return usable ? type : -1;
}

static int find_gpus(WGPUInstance instance, WGPUAdapter *out)
/* The usable adapters, discrete cards first and software last.  Each has to
 * be released. */
{
    static const int order[] = { WGPUAdapterType_DiscreteGPU,
        WGPUAdapterType_IntegratedGPU, WGPUAdapterType_Unknown, WGPUAdapterType_CPU
    };
    WGPUAdapter all[GPU_MAXGPUS];
    int types[GPU_MAXGPUS], numout = 0;
    char name[160];
    size_t num = wgpuInstanceEnumerateAdapters(instance, NULL, NULL);

    if (num > GPU_MAXGPUS || num == 0)
        return 0;
    num = wgpuInstanceEnumerateAdapters(instance, NULL, all);
    for (size_t ii = 0; ii < num; ii++) {
        types[ii] = describe_gpu(all[ii], name, sizeof(name));
        if (types[ii] < 0)
            wgpuAdapterRelease(all[ii]);
    }
    for (int oo = 0; oo < 4; oo++)
        for (size_t ii = 0; ii < num; ii++)
            if (types[ii] == order[oo])
                out[numout++] = all[ii];
    return numout;
}

void list_gpus(void)
/* For -perfinfo: the numbers that -gpu takes */
{
    WGPUAdapter gpus[GPU_MAXGPUS];
    const int usable = (wgpuGetVersion() >> 24 >= GPU_MINVERSION);
    WGPUInstance instance = usable ? wgpuCreateInstance(NULL) : NULL;
    int num = instance ? find_gpus(instance, gpus) : 0;
    char name[160];

    if (num == 0)
        printf("  GPUs                  %s\n", usable ? "none found" :
               "(wgpu-native is too old)");
    for (int ii = 0; ii < num; ii++) {
        describe_gpu(gpus[ii], name, sizeof(name));
        printf("  %-20s  -gpu %d: %s\n", ii ? "" : "GPUs", ii, name);
        wgpuAdapterRelease(gpus[ii]);
    }
    if (instance)
        wgpuInstanceRelease(instance);
}

static int open_gpu(accelgpu *gpu, int gpunum)
{
    WGPUAdapter gpus[GPU_MAXGPUS];
    WGPULimits want = WGPU_LIMITS_INIT;
    WGPUDeviceDescriptor desc = WGPU_DEVICE_DESCRIPTOR_INIT;
    int num;

    if (wgpuGetVersion() >> 24 < GPU_MINVERSION) {
        gpu_fail(gpu, "wgpu-native is version %d, but PRESTO needs %d or later",
                 (int) (wgpuGetVersion() >> 24), GPU_MINVERSION);
        return 0;
    }
    gpu->instance = wgpuCreateInstance(NULL);
    num = gpu->instance ? find_gpus(gpu->instance, gpus) : 0;
    for (int ii = 0; ii < num; ii++)
        if (ii != gpunum)
            wgpuAdapterRelease(gpus[ii]);
    if (gpunum >= num) {
        if (num == 0)
            gpu_fail(gpu, "no GPU was found");
        else
            gpu_fail(gpu, "there is no GPU number %d (accelsearch -perfinfo lists them)",
                     gpunum);
        return 0;
    }
    gpu->adapter = gpus[gpunum];
    describe_gpu(gpu->adapter, gpu->name, sizeof(gpu->name));

    /* Beyond WebGPU's defaults, ask for what matters here */
    if (wgpuAdapterGetLimits(gpu->adapter, &gpu->limits) != WGPUStatus_Success) {
        gpu_fail(gpu, "the card does not tell its limits");
        return 0;
    }
    want.maxStorageBufferBindingSize = gpu->limits.maxStorageBufferBindingSize;
    want.maxBufferSize = gpu->limits.maxBufferSize;
    want.maxComputeWorkgroupStorageSize = gpu->limits.maxComputeWorkgroupStorageSize;
    desc.requiredLimits = &want;
    desc.uncapturedErrorCallbackInfo.callback = on_error;
    desc.uncapturedErrorCallbackInfo.userdata1 = gpu;
    desc.deviceLostCallbackInfo.mode = WGPUCallbackMode_AllowSpontaneous;
    desc.deviceLostCallbackInfo.callback = on_lost;
    desc.deviceLostCallbackInfo.userdata1 = gpu;
    WGPURequestDeviceCallbackInfo cb = { NULL, WGPUCallbackMode_AllowProcessEvents,
        on_device, gpu, NULL
    };
    wgpuAdapterRequestDevice(gpu->adapter, &desc, cb);
    wait_for(gpu, &gpu->opened);
    if (gpu->failed)
        return 0;
    gpu->queue = wgpuDeviceGetQueue(gpu->device);
    return 1;
}

static WGPUBuffer make_buffer(accelgpu *gpu, size_t size, WGPUBufferUsage usage,
                              const void *contents)
/* If contents is not NULL, the buffer starts with them */
{
    WGPUBufferDescriptor desc = WGPU_BUFFER_DESCRIPTOR_INIT;
    desc.size = (size + 3) / 4 * 4;
    desc.usage = usage;
    if (contents)
        desc.usage |= WGPUBufferUsage_CopyDst;
    if (size > gpu->limits.maxBufferSize ||
        ((usage & WGPUBufferUsage_Storage) &&
         size > gpu->limits.maxStorageBufferBindingSize)) {
        gpu_fail(gpu, "the search needs a buffer of %.0f MB, more than the card allows",
                 size / 1048576.0);
        return NULL;
    }
    WGPUBuffer buffer = wgpuDeviceCreateBuffer(gpu->device, &desc);
    if (!buffer)
        gpu_fail(gpu, "the card has no room for a buffer of %.0f MB", size / 1048576.0);
    else if (contents)
        wgpuQueueWriteBuffer(gpu->queue, buffer, 0, contents, desc.size);
    return buffer;
}

static void finish_upload(accelgpu *gpu)
/* Wait until the card has what was written to its buffers.  Before that,
 * wgpu-native keeps a copy. */
{
    WGPUQueueWorkDoneCallbackInfo cb = { NULL, WGPUCallbackMode_AllowProcessEvents,
        on_work_done, gpu, &gpu->uploaded
    };
    wgpuInstanceProcessEvents(gpu->instance);
    if (gpu->failed)
        return;
    gpu->uploaded = 0;
    wgpuQueueSubmit(gpu->queue, 0, NULL);
    wgpuQueueOnSubmittedWorkDone(gpu->queue, cb);
    wait_for(gpu, &gpu->uploaded);
}

static WGPUComputePipeline make_pipeline(accelgpu *gpu, int fftlen, int fundamental)
{
    char *code = make_shader(gpu, fftlen, fundamental);
    WGPUShaderSourceWGSL source = { {NULL, WGPUSType_ShaderSourceWGSL}, strview(code) };
    WGPUShaderModuleDescriptor mdesc = WGPU_SHADER_MODULE_DESCRIPTOR_INIT;
    WGPUComputePipelineDescriptor pdesc = WGPU_COMPUTE_PIPELINE_DESCRIPTOR_INIT;
    WGPUComputePipeline pipe = NULL;

    mdesc.nextInChain = &source.chain;
    WGPUShaderModule module = wgpuDeviceCreateShaderModule(gpu->device, &mdesc);
    if (module && !gpu->failed) {
        pdesc.layout = gpu->pipelayout;
        pdesc.compute.module = module;
        pdesc.compute.entryPoint = strview("main");
        pipe = wgpuDeviceCreateComputePipeline(gpu->device, &pdesc);
    }
    if (module)
        wgpuShaderModuleRelease(module);
    if (!pipe)
        gpu_fail(gpu, "the card did not accept a shader");
    g_free(code);
    return pipe;
}


/* ---- Layout of the search ---- */

static int powers_per_row(const gpuharm *harm, int uselen)
/* Powers of a harmonic that uselen powers of the fundamental need.  The last
 * one is at most number (uselen - 1) * harmnum / numharm, rounded down, + 2:
 * one for its rounding, and one because a row begins at a whole bin.  Their
 * number is rounded up to an even one, for whole bins. */
{
    return (harm->stage == 0) ? uselen :
        ((long long) (uselen - 1) * harm->harmnum / harm->numharm + 4) / 2 * 2;
}

static int gpu_fftlen(const gpuharm *harm, int uselen)
{
    const int need = (powers_per_row(harm, uselen) + 1) / 2 + 2 * harm->offset;
    return MAX(GPU_MINLEN, next2_to_n(need));
}

static int choose_uselen(accelgpu *gpu, int maxfftlen)
/* How many powers per row the card's blocks should have.  With a block
 * normalization they must be the CPU's blocks.  Without one, take the size
 * that costs least per power, over all of the harmonics.  0 if none works. */
{
    const int shortest = gpu->ownblocks ? 32 : gpu->obs->corr_uselen;
    const int longest = gpu->ownblocks ? 2 * maxfftlen : shortest;
    int best = 0;
    double bestcost = 0.0;

    for (int uselen = shortest; uselen <= longest; uselen += 32) {
        /* The harmonic sums, in units of a point of an FFT's pass.  (The 1.5
         * and the 4 are rough.  They only matter for the speed.) */
        double cost = 1.5 * uselen * gpu->numrows * gpu->numharms;
        int fits = 1;
        for (int hh = 0; hh < gpu->numharms; hh++) {
            const int fftlen = gpu_fftlen(&gpu->harms[hh], uselen);
            fits &= (fftlen <= maxfftlen);
            cost += 2.0 * gpu->harms[hh].numrows * fftlen * (log2(fftlen) + 4.0);
        }
        if (fits && (best == 0 || cost / uselen < bestcost)) {
            best = uselen;
            bestcost = cost / uselen;
        }
    }
    return best;
}

static void plan_dispatches(accelgpu *gpu)
/* Cut a batch into dispatches: groups of blocks whose powers fit into the
 * card's memory together, every harmonic of a group, and not more than
 * 65535 workgroups in a row */
{
    const long ffts = gpu->numworkgroups;       /* per block */
    const size_t binding = gpu->limits.maxStorageBufferBindingSize;
    const size_t databytes = MIN(GPU_DATABYTES, binding);
    const size_t powerbytes = MIN(GPU_POWERBYTES, binding);
    const int maxrows = MIN(gpu->limits.maxComputeWorkgroupsPerDimension / 2, 32767);
    size_t num = MIN(GPU_BATCHFFTS / ffts, databytes / (gpu->datalen * sizeof(fcomplex)));

    num = MAX(MIN(num, databytes / gpu->flagbytes), 1);
    gpu->batchblocks = num = MIN(num, (size_t) gpu->numblocks);
    num = MIN(num, MIN(GPU_SUBMITFFTS / ffts, GPU_MAXGROUP));
    if (gpu->powerlen)
        num = MIN(num, powerbytes / 4 / gpu->powerlen);
    gpu->groupblocks = MAX(num, 1);

    int pergroup = 0;
    for (int hh = 0; hh < gpu->numharms; hh++)
        pergroup += (gpu->harms[hh].numrows + maxrows - 1) / maxrows;
    const int numgroups = (gpu->batchblocks + gpu->groupblocks - 1) / gpu->groupblocks;
    gpu->dispatches = (gpudispatch *) calloc((size_t) numgroups * pergroup,
                                             sizeof(gpudispatch));
    long queued = 0;
    for (int bb = 0; bb < gpu->batchblocks; bb += gpu->groupblocks) {
        for (int ii = 1; ii <= gpu->numharms; ii++) {
            const int hh = ii % gpu->numharms;  /* the fundamental last */
            const int numrows = gpu->harms[hh].numrows;
            for (int row = 0; row < numrows; row += maxrows) {
                gpudispatch *dis = &gpu->dispatches[gpu->numdispatches++];
                dis->harm = hh;
                dis->firstblock = bb;
                dis->firstrow = 2 * row;
                dis->x = 2 * MIN(numrows - row, maxrows);
                queued += (long) dis->x * MIN(gpu->batchblocks - bb, gpu->groupblocks);
                dis->submit = (queued >= GPU_SUBMITFFTS);
                if (dis->submit)
                    queued = 0;
            }
        }
    }
}

static int plan_search(accelgpu *gpu, long numcpublocks)
/* Decide on the sizes of everything */
{
    accelobs *obs = gpu->obs;
    int maxfftlen = GPU_MAXLEN;

    gpu->ownblocks = !block_normalized(obs);
    gpu->numstages = obs->numharmstages;
    gpu->numharms = 1 << (gpu->numstages - 1);
    gpu->numrows = gpu->shis[0][0].numkern;
    for (int hh = 0, ss = 0; ss < gpu->numstages; ss++) {
        const int numharm = 1 << ss;
        for (int nn = 1; nn < numharm + !ss; nn += 2, hh++) {
            gpuharm *harm = &gpu->harms[hh];
            harm->numharm = numharm;
            harm->harmnum = nn;
            harm->stage = ss;
            harm->shi = &gpu->shis[ss][nn - 1];
            harm->offset = harm->shi->kern[0][0].kern_half_width;
            harm->numrows = harm->shi->numkern;
            harm->cpubins = harm->shi->kern[0][0].fftlen / ACCEL_NUMBETWEEN;
        }
    }
    while (maxfftlen * sizeof(fcomplex) > gpu->limits.maxComputeWorkgroupStorageSize)
        maxfftlen /= 2;
    gpu->uselen = choose_uselen(gpu, maxfftlen);
    if (gpu->uselen == 0) {
        gpu_fail(gpu, "zmax and wmax are so large that the card's longest FFTs "
                 "(%d points) are too short", maxfftlen);
        return 0;
    }
    for (int hh = 0; hh < gpu->numharms; hh++) {
        gpuharm *harm = &gpu->harms[hh];
        harm->fftlen = gpu_fftlen(harm, gpu->uselen);
        harm->numrs = powers_per_row(harm, gpu->uselen);
        harm->datastart = gpu->datalen;
        gpu->datalen += harm->fftlen;
        gpu->numworkgroups += 2 * harm->numrows;
        if (hh) {
            harm->powerstart = gpu->powerlen;
            gpu->powerlen += (uint32_t) harm->numrows * harm->numrs;
        }
    }
    gpu->blocklen = harm_word(gpu, gpu->numharms);
    gpu->flagbytes = (gpu->numrows + 1) / 2 * 4 + 4;
    gpu->sectionlen = (gpu->uselen + GPU_SECTIONS - 1) / GPU_SECTIONS;
    gpu->numblocks = (long) ceil((double) numcpublocks * obs->corr_uselen / gpu->uselen);
    plan_dispatches(gpu);
    return 1;
}

static void *make_jobs(accelgpu *gpu, size_t *size)
{
    *size = (size_t) gpu->numdispatches * GPU_JOBSTRIDE;
    char *jobs = (char *) calloc(*size, 1);

    for (int dd = 0; dd < gpu->numdispatches; dd++) {
        const gpudispatch *dis = &gpu->dispatches[dd];
        const gpuharm *harm = &gpu->harms[dis->harm];
        gpujob *job = (gpujob *) (jobs + (size_t) dd * GPU_JOBSTRIDE);
        job->data = harm->datastart;
        job->powers = harm->powerstart;
        job->numrs = harm->numrs;
        job->offset = harm->offset;
        job->firstrow = dis->firstrow;
        job->firstblock = dis->firstblock;
    }
    return jobs;
}

static float largest_abs(const float *vals, int n)
/* The largest absolute value.  Floats without their sign order like integers,
 * whose maximum the compiler can vectorize. */
{
    int32_t most = 0;
    for (int ii = 0; ii < n; ii++) {
        int32_t bits;
        memcpy(&bits, vals + ii, sizeof(bits));
        bits &= 0x7fffffff;
        most = (bits > most) ? bits : most;
    }
    float out;
    memcpy(&out, &most, sizeof(out));
    return out;
}

static double make_template(const gpuharm *harm, const fcomplex *kern, int hw,
                            int phase, fcomplex *tmpl, uint32_t *out)
/* One of a row's two templates.  Output m of the CPU's correlation is sum
 * over j of spread[m + j] * conj(k[j]), where spread[2n] is amplitude n and
 * the rest are zeros.  So output 2n + phase only needs every other point of
 * the kernel:  sum over d of amplitude[n + d] * conj(k[2d - phase]).  Returns
 * what a correlation with it has to be multiplied by. */
{
    const int fftlen = harm->fftlen, cpulen = harm->cpubins * ACCEL_NUMBETWEEN;
    const float *vals = (const float *) tmpl;

    memset(tmpl, 0, fftlen * sizeof(fcomplex));
    for (int dd = -hw + phase; dd < hw + phase; dd++) {
        const int to = (dd < 0) ? dd + fftlen : dd;
        const int at = 2 * dd - phase;
        tmpl[to] = kern[(at < 0) ? at + cpulen : at];
    }
    fftwf_execute_dft(harm->plan, (fftwf_complex *) tmpl, (fftwf_complex *) tmpl);
    float scale = largest_abs(vals, 2 * fftlen);
    if (scale == 0.0)
        scale = 1.0;
    const float mult = 32767.0 / scale;
    for (int ii = 0; ii < fftlen; ii++) {
        const float re = vals[2 * ii] * mult, im = vals[2 * ii + 1] * mult;
        const int ire = (int) (re < 0.0f ? re - 0.5f : re + 0.5f);
        const int iim = (int) (im < 0.0f ? im - 0.5f : im + 0.5f);
        out[ii] = ((uint32_t) ire & 0xffff) | (uint32_t) iim << 16;
    }
    return scale / ((double) cpulen * fftlen);  /* with the norms of the FFTs */
}

static void make_templates(accelgpu *gpu, gpuharm *harm)
/* The card's templates for a harmonic, from the CPU's kernels.  They can take
 * gigabytes, so make and upload some rows at a time. */
{
    const int fftlen = harm->fftlen, numzs = harm->shi->numkern_zdim;
    const int cpulen = harm->cpubins * ACCEL_NUMBETWEEN;
    const size_t rowbytes = 2 * (size_t) fftlen * sizeof(uint32_t);
    const int maxrows = MIN(MAX(GPU_UPLOADBYTES / rowbytes, 1), (size_t) harm->numrows);
    double maxscale = 0.0;

    harm->templates = make_buffer(gpu, harm->numrows * rowbytes, WGPUBufferUsage_Storage |
                                  WGPUBufferUsage_CopyDst, NULL);
    if (gpu->failed)
        return;
    uint32_t *templates = (uint32_t *) malloc(maxrows * rowbytes);
    float *scales = (float *) malloc(2 * (size_t) harm->numrows * sizeof(float));
    fcomplex *tmp = gen_cvect(MAX(fftlen, cpulen));
    fftwf_plan inverse;

    harm->plan = fftwf_plan_dft_1d(fftlen, (fftwf_complex *) tmp, (fftwf_complex *) tmp,
                                   -1, FFTW_ESTIMATE);
    inverse = fftwf_plan_dft_1d(cpulen, (fftwf_complex *) tmp, (fftwf_complex *) tmp,
                                +1, FFTW_ESTIMATE);
    for (int first = 0; first < harm->numrows && !gpu->failed; first += maxrows) {
        const int end = MIN(first + maxrows, harm->numrows);
#ifdef _OPENMP
#pragma omp parallel reduction(max:maxscale)
#endif
        {
            fcomplex *kern = gen_cvect(cpulen), *tmpl = gen_cvect(fftlen);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (int row = first; row < end; row++) {
                const kernel *from = &harm->shi->kern[row / numzs][row % numzs];

                /* Undo the FFT of the CPU's kernel */
                memcpy(kern, from->data, cpulen * sizeof(fcomplex));
                fftwf_execute_dft(inverse, (fftwf_complex *) kern, (fftwf_complex *) kern);
                for (int phase = 0; phase < 2; phase++) {
                    const double scale =
                        make_template(harm, kern, from->kern_half_width, phase, tmpl,
                                      templates + (2 * (size_t) (row - first) + phase) *
                                      fftlen);
                    scales[2 * (size_t) row + phase] = scale * scale;
                    maxscale = fmax(maxscale, scale);
                }
            }
            vect_free(kern);
            vect_free(tmpl);
        }
        wgpuQueueWriteBuffer(gpu->queue, harm->templates, first * rowbytes, templates,
                             (end - first) * rowbytes);
        finish_upload(gpu);
    }
    /* |output error| <= |FFT of the data| x |template error|.  The former is
     * sqrt(fftlen) x |data|, and the latter, with 2 fftlen numbers that are
     * each off by up to half a step, at most sqrt(2 fftlen) x step / 2.
     * (0.51 is for the rounding of mult and of the products.) */
    harm->template_error = 0.51 * sqrt(2.0) * fftlen * maxscale / 32767.0;
    harm->scales = make_buffer(gpu, 2 * (size_t) harm->numrows * sizeof(float),
                               WGPUBufferUsage_Storage, scales);
    fftwf_destroy_plan(inverse);
    vect_free(tmp);
    free(templates);
    free(scales);
}

static uint32_t *make_rows(accelgpu *gpu, size_t *size)
/* Where the powers of each harmonic's row start, for each row of the fundamental */
{
    const int numsubs = gpu->numharms - 1, numzs = gpu->shis[0][0].numkern_zdim;
    *size = (size_t) gpu->numrows * MAX(numsubs, 1) * sizeof(uint32_t);
    uint32_t *rows = (uint32_t *) calloc(*size, 1);

    for (int row = 0; row < gpu->numrows; row++)
        for (int hh = 1; hh <= numsubs; hh++) {
            const gpuharm *harm = &gpu->harms[hh];
            rows[(size_t) row * numsubs + hh - 1] = harm->powerstart + harm->numrs *
                (uint32_t) subharm_row(harm->numharm, harm->harmnum, row / numzs,
                                       row % numzs, harm->shi, gpu->obs);
        }
    return rows;
}

static WGPUBindGroup make_binding(accelgpu *gpu, const gpuharm *harm,
                                  const gpubatch *batch)
{
    WGPUBuffer buffers[9] = { gpu->jobs, batch->data, harm->templates, harm->scales,
        gpu->turns, gpu->rows, batch->blocks, gpu->powers, batch->flags
    };
    WGPUBindGroupEntry entries[9] = { 0 };
    WGPUBindGroupDescriptor desc = WGPU_BIND_GROUP_DESCRIPTOR_INIT;

    for (int ii = 0; ii < 9; ii++) {
        entries[ii].binding = ii;
        entries[ii].buffer = buffers[ii];
        entries[ii].size = ii ? wgpuBufferGetSize(buffers[ii]) : sizeof(gpujob);
    }
    desc.layout = gpu->layout;
    desc.entryCount = 9;
    desc.entries = entries;
    return wgpuDeviceCreateBindGroup(gpu->device, &desc);
}

static int fill_gpu(accelgpu *gpu)
/* Everything on the card that does not depend on the data */
{
    const WGPUBufferUsage storage = WGPUBufferUsage_Storage;
    WGPUBindGroupLayoutEntry entries[9] = { 0 };
    WGPUBindGroupLayoutDescriptor ldesc = WGPU_BIND_GROUP_LAYOUT_DESCRIPTOR_INIT;
    WGPUPipelineLayoutDescriptor pdesc = WGPU_PIPELINE_LAYOUT_DESCRIPTOR_INIT;
    size_t size;
    void *contents;

    contents = make_jobs(gpu, &size);
    gpu->jobs = make_buffer(gpu, size, WGPUBufferUsage_Uniform, contents);
    free(contents);
    contents = make_rows(gpu, &size);
    gpu->rows = make_buffer(gpu, size, storage, contents);
    free(contents);
    fcomplex *turns = gen_cvect(GPU_MAXLEN);
    for (int ii = 0; ii < GPU_MAXLEN; ii++) {
        turns[ii].r = cos(TWOPI * ii / GPU_MAXLEN);
        turns[ii].i = sin(TWOPI * ii / GPU_MAXLEN);
    }
    gpu->turns = make_buffer(gpu, GPU_MAXLEN * sizeof(fcomplex), storage, turns);
    vect_free(turns);
    gpu->powers = make_buffer(gpu, 4 * ((size_t) gpu->powerlen * gpu->groupblocks + 1),
                              storage, NULL);
    for (int bb = 0; bb < 2; bb++) {
        gpubatch *batch = &gpu->batches[bb];
        const size_t num = gpu->batchblocks;
        batch->data = make_buffer(gpu, num * gpu->datalen * sizeof(fcomplex),
                                  storage | WGPUBufferUsage_CopyDst, NULL);
        batch->blocks = make_buffer(gpu, num * gpu->blocklen * 4,
                                    storage | WGPUBufferUsage_CopyDst, NULL);
        batch->flags = make_buffer(gpu, num * gpu->flagbytes, storage |
                                   WGPUBufferUsage_CopyDst | WGPUBufferUsage_CopySrc,
                                   NULL);
        batch->readback = make_buffer(gpu, num * gpu->flagbytes,
                                      WGPUBufferUsage_MapRead | WGPUBufferUsage_CopyDst,
                                      NULL);
        batch->all = (unsigned char *) calloc(num, 1);
    }
    /* They take longest, so find out first if something else does not fit */
    for (int hh = 0; hh < gpu->numharms && !gpu->failed; hh++)
        make_templates(gpu, &gpu->harms[hh]);
    if (gpu->failed)
        return 0;

    for (int ii = 0; ii < 9; ii++) {
        entries[ii].binding = ii;
        entries[ii].visibility = WGPUShaderStage_Compute;
        entries[ii].buffer.type = (ii == 0) ? WGPUBufferBindingType_Uniform :
            (ii < 7) ? WGPUBufferBindingType_ReadOnlyStorage : WGPUBufferBindingType_Storage;
        entries[ii].buffer.hasDynamicOffset = (ii == 0);
    }
    ldesc.entryCount = 9;
    ldesc.entries = entries;
    gpu->layout = wgpuDeviceCreateBindGroupLayout(gpu->device, &ldesc);
    pdesc.bindGroupLayoutCount = 1;
    pdesc.bindGroupLayouts = &gpu->layout;
    gpu->pipelayout = wgpuDeviceCreatePipelineLayout(gpu->device, &pdesc);
    for (int hh = 1; hh < gpu->numharms && !gpu->failed; hh++) {
        WGPUComputePipeline *pipe = &gpu->corrpipes[len_index(gpu->harms[hh].fftlen)];
        if (!*pipe)
            *pipe = make_pipeline(gpu, gpu->harms[hh].fftlen, 0);
    }
    if (!gpu->failed)
        gpu->fundpipe = make_pipeline(gpu, gpu->harms[0].fftlen, 1);
    for (int hh = 0; hh < gpu->numharms && !gpu->failed; hh++)
        for (int bb = 0; bb < 2; bb++)
            gpu->harms[hh].bind[bb] = make_binding(gpu, &gpu->harms[hh],
                                                   &gpu->batches[bb]);
    gpu->hostdata = gen_cvect((long) gpu->batchblocks * gpu->datalen);
    gpu->hostblocks = (uint32_t *) malloc((size_t) gpu->batchblocks * gpu->blocklen * 4);
    wgpuInstanceProcessEvents(gpu->instance);
    return !gpu->failed;
}

static void free_gpu(accelgpu *gpu)
{
#define RELEASE(kind, object) if (object) wgpu##kind##Release(object)
    for (int hh = 0; hh < gpu->numharms; hh++) {
        gpuharm *harm = &gpu->harms[hh];
        for (int bb = 0; bb < 2; bb++)
            RELEASE(BindGroup, harm->bind[bb]);
        RELEASE(Buffer, harm->templates);
        RELEASE(Buffer, harm->scales);
        if (harm->plan)
            fftwf_destroy_plan(harm->plan);
    }
    for (int bb = 0; bb < 2; bb++) {
        RELEASE(Buffer, gpu->batches[bb].data);
        RELEASE(Buffer, gpu->batches[bb].blocks);
        RELEASE(Buffer, gpu->batches[bb].flags);
        RELEASE(Buffer, gpu->batches[bb].readback);
        free(gpu->batches[bb].all);
    }
    for (int ii = 0; ii < GPU_NUMLENS; ii++)
        RELEASE(ComputePipeline, gpu->corrpipes[ii]);
    RELEASE(ComputePipeline, gpu->fundpipe);
    RELEASE(PipelineLayout, gpu->pipelayout);
    RELEASE(BindGroupLayout, gpu->layout);
    RELEASE(Buffer, gpu->jobs);
    RELEASE(Buffer, gpu->turns);
    RELEASE(Buffer, gpu->rows);
    RELEASE(Buffer, gpu->powers);
    RELEASE(Queue, gpu->queue);
    RELEASE(Device, gpu->device);
    RELEASE(Adapter, gpu->adapter);
    RELEASE(Instance, gpu->instance);
#undef RELEASE
    if (gpu->hostdata)
        vect_free(gpu->hostdata);
    free(gpu->hostblocks);
    free(gpu->dispatches);
    free(gpu);
}


/* ---- The search ---- */

static void block_cutoffs(accelgpu *gpu, const double *errs, uint32_t *out)
/* The cutoffs for one block, given the largest error e_h of each harmonic's
 * amplitudes.  A sum of powers P is then off by at most 2 sqrt(P) E + E^2,
 * where E^2 is the sum of e_h^2 (Cauchy-Schwarz).  So if the CPU finds P > cut,
 * the card finds at least (sqrt(cut) - E)^2. */
{
    double errsq = 0.0;

    for (int ss = 0, hh = 0; ss < gpu->numstages; ss++) {
        for (; hh < gpu->numharms && gpu->harms[hh].stage == ss; hh++)
            errsq += errs[hh] * errs[hh];
        /* (1 - 1e-5) is for the rounding of the harmonic sums themselves */
        const double amp = sqrt(gpu->obs->powcut[ss]) * (1.0 - 1e-5) - sqrt(errsq);
        /* A cutoff of -1 flags every row */
        const float cut = (amp > 0.0) ? (float) (amp * amp) : -1.0f;
        memcpy(out + ss, &cut, sizeof(cut));
    }
}

static double sum_powers(const fcomplex *amps, int num)
{
    double sum = 0.0;
#ifdef _OPENMP
#pragma omp simd reduction(+:sum)
#endif
    for (int ii = 0; ii < num; ii++)
        sum += (double) amps[ii].r * amps[ii].r + (double) amps[ii].i * amps[ii].i;
    return sum;
}

static int prepare_block(accelgpu *gpu, double startr, fcomplex *data, uint32_t *block,
                         fcomplex *amps, float *powers)
/* The CPU's share of a block: each harmonic's normalized and FFTd amplitudes,
 * the cutoffs, and where the harmonics' powers are.  Returns 1 if the card
 * cannot search the block, and the CPU must search all of its rows. */
{
    const long long twor = llrint(startr * ACCEL_RDR);
    double errs[GPU_MAXSUBS + 1];
    int all = 0;

    for (int hh = 0; hh < gpu->numharms; hh++) {
        const gpuharm *harm = &gpu->harms[hh];
        const int fftlen = harm->fftlen;
        /* The CPU's FFTs hold this many amplitudes, and its normalization
         * uses all of them */
        const int numdata = gpu->ownblocks ? fftlen : harm->cpubins;
        const int numcopy = MIN(numdata, fftlen);
        /* The subharmonic's first power is at rint(twor * harmnum / numharm)
         * half bins, rounded down to a whole bin */
        const double firstr = rint((double) twor * harm->harmnum / harm->numharm);
        const long long rlo = (long long) floor(firstr * ACCEL_DR);
        fcomplex *out = data + harm->datastart;
        /* The CPU's powers are rounded too, and its blocks can begin before
         * and end after this one.  Get the amplitudes of all that overlap. */
        const int pad = gpu->ownblocks ? harm->cpubins : 0;

        get_normalized_amplitudes(rlo - harm->offset - pad, numdata + 2 * pad, gpu->obs,
                                  powers, amps);
        const double sum = sum_powers(amps + pad, numcopy);
        const double cpusum = sum + sum_powers(amps, pad) +
            sum_powers(amps + pad + numcopy, numdata - numcopy + pad);
        memcpy(out, amps + pad, numcopy * sizeof(fcomplex));
        paddata(out, fftlen, fftlen - numcopy);
        errs[hh] = sqrt(sum) * (harm->template_error + GPU_ROUNDING) +
            sqrt(cpusum) * GPU_ROUNDING;
        all |= !(cpusum < GPU_MAXSUMSQ);        /* also if it is NaN */
        fftwf_execute_dft(harm->plan, (fftwf_complex *) out, (fftwf_complex *) out);

        if (hh) {
            /* Power k of the fundamental needs the subharmonic's half bin
             * rint((twor + k) * harmnum / numharm).  Split off an even number
             * of half bins, so that the card's small integers round halves to
             * even just like the whole ones. */
            const long long product = twor * harm->harmnum;
            const long long rem = product % (2 * harm->numharm);
            const long long even = (product - rem) / harm->numharm;
            block[harm_word(gpu, hh)] = (uint32_t) rem;
            block[harm_word(gpu, hh) + 1] = (uint32_t) (even - 2 * rlo);
        }
    }
    block_cutoffs(gpu, errs, block);
    return all;
}

static void start_batch(accelgpu *gpu, int which, double startr, double step,
                        int numblocks)
/* Prepare blocks on the CPU and give them to the card.  They begin at startr,
 * startr + step, ... */
{
    gpubatch *batch = &gpu->batches[which];
    WGPUCommandEncoder encoder = NULL;
    WGPUComputePassEncoder pass = NULL;
    const WGPUQueueWorkDoneCallbackInfo done = { NULL,
        WGPUCallbackMode_AllowProcessEvents, on_work_done, gpu, NULL
    };
    int maxdata = 0;

    batch->numblocks = numblocks;
    batch->mapped = 0;
    for (int hh = 0; hh < gpu->numharms; hh++)
        maxdata = MAX(maxdata, gpu->harms[hh].fftlen + 2 * gpu->harms[hh].cpubins);
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        fcomplex *amps = gen_cvect(maxdata);
        float *powers = gen_fvect(maxdata);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int bb = 0; bb < numblocks; bb++)
            batch->all[bb] =
                prepare_block(gpu, startr + bb * step,
                              gpu->hostdata + (size_t) bb * gpu->datalen,
                              gpu->hostblocks + (size_t) bb * gpu->blocklen, amps, powers);
        vect_free(amps);
        vect_free(powers);
    }
    if (gpu->failed)
        return;
    wgpuQueueWriteBuffer(gpu->queue, batch->data, 0, gpu->hostdata,
                         (size_t) numblocks * gpu->datalen * sizeof(fcomplex));
    wgpuQueueWriteBuffer(gpu->queue, batch->blocks, 0, gpu->hostblocks,
                         (size_t) numblocks * gpu->blocklen * sizeof(uint32_t));

    /* The last batch of a search may be short: leave out the blocks it lacks */
    wgpuInstanceProcessEvents(gpu->instance);
    for (int dd = 0; dd < gpu->numdispatches &&
         gpu->dispatches[dd].firstblock < numblocks && !gpu->failed; dd++) {
        const gpudispatch *dis = &gpu->dispatches[dd];
        const gpuharm *harm = &gpu->harms[dis->harm];
        const uint32_t offset = dd * GPU_JOBSTRIDE;
        const int last = (dd + 1 == gpu->numdispatches || dis[1].firstblock >= numblocks);

        if (!encoder) {
            encoder = wgpuDeviceCreateCommandEncoder(gpu->device, NULL);
            if (dd == 0)
                wgpuCommandEncoderClearBuffer(encoder, batch->flags, 0,
                                              numblocks * gpu->flagbytes);
            pass = wgpuCommandEncoderBeginComputePass(encoder, NULL);
        }
        wgpuComputePassEncoderSetPipeline(pass, dis->harm ?
                                          gpu->corrpipes[len_index(harm->fftlen)] :
                                          gpu->fundpipe);
        wgpuComputePassEncoderSetBindGroup(pass, 0, harm->bind[which], 1, &offset);
        wgpuComputePassEncoderDispatchWorkgroups(pass, dis->x,
                                                 MIN(numblocks - dis->firstblock,
                                                     gpu->groupblocks), 1);
        if (dis->submit || last) {
            wgpuComputePassEncoderEnd(pass);
            wgpuComputePassEncoderRelease(pass);
            if (last)
                wgpuCommandEncoderCopyBufferToBuffer(encoder, batch->flags, 0,
                                                     batch->readback, 0,
                                                     numblocks * gpu->flagbytes);
            WGPUCommandBuffer commands = wgpuCommandEncoderFinish(encoder, NULL);
            /* Errors in a submit are fatal (see restart_on_cpu()), so look for
             * earlier ones first */
            wgpuInstanceProcessEvents(gpu->instance);
            if (commands && !gpu->failed) {
                wgpuQueueSubmit(gpu->queue, 1, &commands);
                wgpuQueueOnSubmittedWorkDone(gpu->queue, done);
            }
            if (commands)
                wgpuCommandBufferRelease(commands);
            wgpuCommandEncoderRelease(encoder);
            encoder = NULL;
        }
    }
    if (gpu->failed)
        return;
    WGPUBufferMapCallbackInfo cb = { NULL, WGPUCallbackMode_AllowProcessEvents,
        on_mapped, &batch->mapped, NULL
    };
    wgpuBufferMapAsync(batch->readback, WGPUMapMode_Read, 0,
                       numblocks * gpu->flagbytes, cb);
}

static const uint16_t *finish_batch(accelgpu *gpu, int which)
/* Wait for a batch's flags, 16 bits for each block and row.  NULL if the
 * card failed, or did not do all of the work.  Unmap the batch's readback
 * buffer after use. */
{
    gpubatch *batch = &gpu->batches[which];
    const void *flags = NULL;

    wait_for(gpu, &batch->mapped);
    if (!gpu->failed && batch->mapped > 0)
        flags = wgpuBufferGetConstMappedRange(batch->readback, 0,
                                              batch->numblocks * gpu->flagbytes);
    if (!flags) {
        gpu_fail(gpu, "the card's results could not be read");
        return NULL;
    }
    /* Without this check, work that a driver dropped would look like no hits */
    const size_t words = gpu->flagbytes / 4;
    for (int bb = 0; bb < batch->numblocks; bb++) {
        const uint32_t count = ((const uint32_t *) flags)[(bb + 1) * words - 1];
        if (count != gpu->numworkgroups) {
            gpu_fail(gpu, "the card did only %u of the %u parts of a block", count,
                     gpu->numworkgroups);
            wgpuBufferUnmap(batch->readback);
            return NULL;
        }
    }
    return (const uint16_t *) flags;
}

typedef struct testhit {
    size_t row;                 /* of all the blocks' */
    int stage, section;
    float pow;
} testhit;

static fcomplex *make_noise(int num)
/* Amplitudes of normalized noise:  their powers have a mean of 1 */
{
    fcomplex *amps = gen_cvect(num);
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_mt19937);      /* always the same seed */
    for (int ii = 0; ii < num; ii++) {
        amps[ii].r = gsl_ran_gaussian(rng, sqrt(0.5));
        amps[ii].i = gsl_ran_gaussian(rng, sqrt(0.5));
    }
    gsl_rng_free(rng);
    return amps;
}

static testhit *find_testhits(accelgpu *gpu, double startr, double step, int numblocks,
                              int stride, long *numhits)
/* The CPU's hits in every stride-th row of some of the card's blocks */
{
    accelobs *obs = gpu->obs;
    accelwork *ws = create_accelwork(gpu->shis, obs);
    const double blockr = gpu->uselen * ACCEL_DR, cpur = obs->corr_uselen * ACCEL_DR;
    signed char *top = (signed char *) malloc(gpu->numrows);
    testhit *out = NULL;
    long num = 0, max = 0;

    for (int bb = 0; bb < numblocks; bb++, startr += step) {
        for (int ii = 0; ii < gpu->numrows; ii++)
            top[ii] = (ii % stride == bb % stride) ? gpu->numstages - 1 : -1;
        /* As many of the CPU's blocks as cover the card's */
        for (double rr = startr; rr < startr + blockr; rr += cpur) {
            int numnew;
            search_block(top, rr, rr + cpur - ACCEL_DR, gpu->shis, obs, ws);
            const accelhit *hits = take_accelhits(ws, &numnew);
            if (num + numnew > max) {
                max = 2 * (num + numnew);
                out = (testhit *) realloc(out, max * sizeof(testhit));
            }
            for (int ii = 0; ii < numnew; ii++) {
                const int nh = hits[ii].numharm;
                const int iz = (int) rint((hits[ii].zz * nh - obs->zlo) / ACCEL_DZ);
                const int iw = (int) rint((hits[ii].ww * nh - obs->wlo) / ACCEL_DW);
                const int ir = (int) rint((hits[ii].rr * nh - startr) / ACCEL_DR);
                if (ir >= gpu->uselen)
                    continue;   /* past the end of the card's */
                testhit *hit = &out[num++];
                hit->row = (size_t) bb * gpu->numrows +
                    iw * gpu->shis[0][0].numkern_zdim + iz;
                hit->stage = g_bit_storage(nh) - 1;     /* log2(nh) */
                hit->section = ir / gpu->sectionlen;
                hit->pow = hits[ii].pow;
            }
        }
    }
    free_accelwork(ws);
    free(top);
    *numhits = num;
    return out;
}

static int check_gpu(accelgpu *gpu)
/* Compare the card with the CPU on up to ~1000 rows of a few blocks of noise,
 * with cutoffs that up to half of the rows pass.  The card must set every flag
 * (of a stage, or of a section) that the CPU would, and hardly any other.  Each
 * cutoff is just below the highest power of some row, so that the card also
 * fails if its powers are off by more than they should be. */
{
    accelobs test = *gpu->obs, *obs = gpu->obs;
    const int perbatch = MIN(gpu->batchblocks, 3);
    const int numblocks = 2 * perbatch;         /* both batches' buffers */
    const int step = gpu->uselen / 2 + 7;
    const int numbins = 4 * (numblocks * step + gpu->harms[0].fftlen +
                             ACCEL_NUMBETWEEN * gpu->harms[0].cpubins);
    /* Odd starts, so that the subharmonics begin between their bins */
    const double startr = numbins / 2 + 1;
    const int stride = 1 + (int) ((double) gpu->numrows * numblocks / 1000);
    float powcut[GPU_MAXSTAGES];
    uint16_t *want = (uint16_t *) calloc((size_t) numblocks * gpu->numrows, sizeof(uint16_t));
    long missed = 0, extra = 0, flagged = 0, numhits;

    test.fft = make_noise(numbins);
    test.dat_input = 1;         /* the spectrum is in test.fft */
    test.numbins = test.highestbin = test.rhi = numbins;
    test.lobin = 0;
    test.nph = 0.0;
    test.norm_type = 2;         /* but gpu->ownblocks stays as it is */
    test.powcut = powcut;
    for (int ss = 0; ss < gpu->numstages; ss++)
        powcut[ss] = power_for_sigma(0.0, 1 << ss, gpu->uselen);

    gpu->obs = &test;
    testhit *hits = find_testhits(gpu, startr, step, numblocks, stride, &numhits);
    for (int ss = 0; ss < gpu->numstages; ss++) {
        const testhit *top = NULL;      /* of the row with the first hit */
        for (long ii = 0; ii < numhits; ii++)
            if (hits[ii].stage == ss &&
                (!top || (hits[ii].row == top->row && hits[ii].pow > top->pow)))
                top = &hits[ii];
        if (top)
            powcut[ss] = nextafterf(top->pow, 0.0);
    }
    for (long ii = 0; ii < numhits; ii++)
        if (hits[ii].pow > powcut[hits[ii].stage])
            want[hits[ii].row] |= 1 << hits[ii].stage |
                1 << (GPU_MAXSTAGES + hits[ii].section);
    free(hits);
    for (int which = 0; which < 2; which++)
        start_batch(gpu, which, startr + which * perbatch * step, step, perbatch);
    for (int which = 0; which < 2; which++) {
        const uint16_t *flags = finish_batch(gpu, which);
        if (!flags)
            break;
        for (int bb = 0; bb < perbatch; bb++) {
            const int block = which * perbatch + bb;
            const uint16_t *got = flags + bb * (gpu->flagbytes / sizeof(uint16_t));
            for (int ii = block % stride; ii < gpu->numrows; ii += stride)
                for (int ss = 0; ss < GPU_MAXSTAGES + GPU_SECTIONS; ss++) {
                    const int cpu = want[(size_t) block * gpu->numrows + ii] >> ss & 1;
                    const int card = got[ii] >> ss & 1;
                    flagged += card;
                    missed += cpu && !card;
                    extra += card && !cpu;
                }
        }
        wgpuBufferUnmap(gpu->batches[which].readback);
    }
    gpu->obs = obs;
    /* The card's lower cutoffs cost some extra flags.  They are harmless, so
     * the limit is only for a card that does not work. */
    if (!gpu->failed && (missed || extra > 5 + flagged / 10))
        gpu_fail(gpu, "the card computes wrong powers (it missed %ld flags and has %ld "
                 "too many, of %ld, in a test)", missed, extra, flagged);
    vect_free(test.fft);
    free(want);
    return !gpu->failed;
}

static void flag_row(accelgpu *gpu, signed char **tops, long numblocks, int row,
                     unsigned int flags, long start)
/* Note that the CPU has to search a row, in every block of its own that one
 * of the row's flagged sections overlaps.  start is the number of the row's
 * first power, from the start of block 0, and tops[blk][row] the last stage to
 * search. */
{
    const int cpulen = gpu->obs->corr_uselen;
    /* The highest bit that is set */
    const signed char top = g_bit_nth_msf(flags & ((1 << GPU_MAXSTAGES) - 1), -1);

    for (int ss = 0; ss < GPU_SECTIONS; ss++) {
        if (!(flags >> (GPU_MAXSTAGES + ss) & 1))
            continue;
        const long first = start + ss * gpu->sectionlen;
        const long last = first + gpu->sectionlen - 1;
        for (long blk = first / cpulen; blk <= last / cpulen && blk < numblocks; blk++) {
            if (!tops[blk]) {
                tops[blk] = (signed char *) malloc(gpu->numrows);
                memset(tops[blk], -1, gpu->numrows);
            }
            tops[blk][row] = MAX(tops[blk][row], top);
        }
    }
}

static long search_blocks(accelgpu *gpu, GSList **cands, const double *starts,
                          long numblocks)
/* Search the CPU's blocks with the card, and return how many were finished */
{
    accelobs *obs = gpu->obs;
    const double gpur = gpu->uselen * ACCEL_DR, cpur = obs->corr_uselen * ACCEL_DR;
    const long numbatches = (gpu->numblocks + gpu->batchblocks - 1) / gpu->batchblocks;
    const unsigned int allflags = ((1 << GPU_SECTIONS) - 1) << GPU_MAXSTAGES |
        ((1 << gpu->numstages) - 1);
#ifdef _OPENMP
    const int ncpus = omp_get_max_threads();
#else
    const int ncpus = 1;
#endif
    long done = 0, numflagged = 0, numsearched = 0;
    double waited = 0.0;
    /* Each block's rows, if any, for the CPU */
    signed char **tops = (signed char **) calloc(numblocks, sizeof(signed char *));
    accelwork **works = (accelwork **) calloc(ncpus, sizeof(accelwork *));

    for (int ii = 0; ii < ncpus; ii++)
        works[ii] = create_accelwork(gpu->shis, obs);

    /* While the card computes a batch, the CPU prepares the next one and
     * searches the flagged rows of the one before */
    for (long bb = 0; bb <= numbatches; bb++) {
        const long first = bb * gpu->batchblocks;
        long ready = numblocks;

        if (bb < numbatches)
            start_batch(gpu, bb % 2, starts[0] + first * gpur, gpur,
                        MIN(gpu->numblocks - first, gpu->batchblocks));
        if (bb == 0)
            continue;

        /* Turn the last batch's flags into rows of the CPU's blocks */
        const gpubatch *batch = &gpu->batches[(bb - 1) % 2];
        const double waitstart = seconds();
        const uint16_t *flags = finish_batch(gpu, (bb - 1) % 2);
        waited += seconds() - waitstart;
        if (!flags)
            break;
        for (int gg = 0; gg < batch->numblocks; gg++) {
            const uint16_t *rows = flags + gg * (gpu->flagbytes / sizeof(uint16_t));
            const long start = (first - gpu->batchblocks + gg) * gpu->uselen;
            for (int ii = 0; ii < gpu->numrows; ii++) {
                const unsigned int bits = batch->all[gg] ? allflags : rows[ii];
                if (bits)
                    flag_row(gpu, tops, numblocks, ii, bits, start);
            }
        }
        wgpuBufferUnmap(batch->readback);
        /* The CPU's blocks that end before the next batch begins */
        if (bb < numbatches)
            ready = MIN(numblocks, first * gpu->uselen / obs->corr_uselen);

        /* Search them, in parallel, and add the hits in block order, as the
         * search on the CPU does */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) ordered num_threads(ncpus) \
    reduction(+:numflagged, numsearched)
#endif
        for (long blk = done; blk < ready; blk++) {
#ifdef _OPENMP
            accelwork *ws = works[omp_get_thread_num()];
#else
            accelwork *ws = works[0];
#endif
            if (tops[blk]) {
                for (int ii = 0; ii < gpu->numrows; ii++)
                    numflagged += (tops[blk][ii] >= 0);
                numsearched++;
                search_block(tops[blk], starts[blk], starts[blk] + cpur - ACCEL_DR,
                             gpu->shis, obs, ws);
            }
#ifdef _OPENMP
#pragma omp ordered
#endif
            *cands = insert_accelhits(*cands, ws, obs);
            free(tops[blk]);
            tops[blk] = NULL;
        }
        if (ready > done)
            print_percent_complete(starts[ready - 1] - obs->rlo,
                                   obs->highestbin - obs->rlo, "search", 0);
        done = ready;
    }

    if (gpu->failed)
        printf("\n\nWARNING:  the GPU failed, so the CPU searches the rest:\n  %s.\n\n",
               gpu->message);
    else
        printf("\n\nThe CPU searched %.3f%% of the rows, in %ld of %ld blocks, again.  "
               "It waited %.2f s for the GPU.\n",
               100.0 * numflagged / gpu->numrows / numblocks, numsearched, numblocks,
               waited);
    fflush(stdout);
    for (long blk = done; blk < numblocks; blk++)
        free(tops[blk]);
    for (int ii = 0; ii < ncpus; ii++)
        free_accelwork(works[ii]);
    free(works);
    free(tops);
    return done;
}

static char **restart_args;
static const char *restart_env = "PRESTO_GPU_ABORTED";

static void restart_on_cpu(int sig)
/* wgpu-native aborts the program if the card is gone when it gets work, and
 * then no state can be trusted.  So start again, without the card.  (If the
 * CPU's part was to blame, the second run is aborted as well.) */
{
    sigset_t none;
    sigemptyset(&none);
    pthread_sigmask(SIG_SETMASK, &none, NULL);
    signal(sig, SIG_DFL);
    execvp(restart_args[0], restart_args);
    raise(sig);
}

long accel_gpu_search(GSList **cands, int gpunum, subharminfo **shis, accelobs *obs,
                      const double *starts, long numblocks, char **argv)
/* The main search loop over the CPU's blocks, which begin at starts[], with
 * GPU number gpunum.  The candidates are added to cands, as in a search on the
 * CPU.  Returns how many blocks are done:  0 if the card cannot do this search,
 * and not all if it failed on the way.  The CPU has to search the rest.  If
 * that is impossible the program starts again, with argv, on the CPU. */
{
    const double begin = seconds();
    long done = 0;

    if (getenv(restart_env)) {
        printf("WARNING:  the search on the GPU was aborted (see the message before this\n"
               "  second start), so searching on the CPU.\n\n");
        unsetenv(restart_env);
        return 0;
    }
    restart_args = argv;
    setenv(restart_env, "1", 1);
    void (*oldhandler)(int) = signal(SIGABRT, restart_on_cpu);

    accelgpu *gpu = (accelgpu *) calloc(1, sizeof(accelgpu));
    gpu->obs = obs;
    gpu->shis = shis;
    if (open_gpu(gpu, gpunum) && plan_search(gpu, numblocks) && fill_gpu(gpu) &&
        check_gpu(gpu)) {
        printf("Searching on GPU %d:  %s\n", gpunum, gpu->name);
        printf("  %ld blocks of %.0f Fourier bins, %d at a time.  Set-up took %.2f s.\n\n",
               gpu->numblocks, gpu->uselen * ACCEL_DR, gpu->batchblocks,
               seconds() - begin);
        fflush(stdout);
        done = search_blocks(gpu, cands, starts, numblocks);
    } else {
        printf("WARNING:  cannot search on a GPU, so searching on the CPU:\n  %s.\n\n",
               gpu->message);
    }
    free_gpu(gpu);
    signal(SIGABRT, oldhandler);
    unsetenv(restart_env);
    return done;
}

#endif                          /* USE_WEBGPU */
