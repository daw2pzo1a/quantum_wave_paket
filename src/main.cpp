#include "physics.h"
#include "raylib.h"
#define RAYGUI_IMPLEMENTATION
#include "raygui.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <unordered_map>
#include <vector>

static Font font;
static const Color background = {14,21,32,255};
static const Color panel = {23,33,48,255};
static const Color ink = {227,236,247,255};
static const Color muted = {145,166,192,255};
static const Color cyan = {65,213,217,255};
static const Color amber = {255,186,92,255};

// Рисует текст переносимым кириллическим шрифтом.
void text(const char* value,float x,float y,int size = 17,Color color = ink) {
    DrawTextEx(font,value,{x,y},static_cast<float>(size),0,color);
}

// Изменяет число ползунком или точным вводом с подтверждением Enter.
void slider(const char* label,float y,double& value,double minimum,double maximum,double quantum = 0.001) {
    struct Field {char buffer[48] = {}; bool edit = false;};
    static std::unordered_map<std::string,Field> fields;
    auto& field = fields[label];
    text(label,29,y,15);
    float number = static_cast<float>(value);
    GuiSliderBar({30,y+27,181,15},nullptr,nullptr,&number,static_cast<float>(minimum),static_cast<float>(maximum));
    if(std::abs(number-value)>1e-7) value = std::clamp(std::round(number/quantum)*quantum,minimum,maximum);
    if(!field.edit) std::snprintf(field.buffer,sizeof(field.buffer),"%.5g",value);
    if(GuiTextBox({223,y+20,86,28},field.buffer,sizeof(field.buffer),field.edit)) {
        field.edit = !field.edit;
        if(!field.edit) {
            char* end = nullptr;
            double entered = std::strtod(field.buffer,&end);
            if(end!=field.buffer && *end=='\0' && std::isfinite(entered)) {
                if(quantum>=1) entered = std::round(entered);
                value = std::clamp(entered,minimum,maximum);
            }
        }
    }
}

// Интерполирует два цвета для непрерывной шкалы значений.
Color blend(Color a,Color b,double t) {
    t = std::clamp(t,0.0,1.0);
    return {static_cast<unsigned char>(a.r+(b.r-a.r)*t),static_cast<unsigned char>(a.g+(b.g-a.g)*t),
        static_cast<unsigned char>(a.b+(b.b-a.b)*t),255};
}

// Сопоставляет плотности последовательную шкалу, потенциалу — шкалу двух знаков.
Color colorFor(double value,double scale,bool potential) {
    double t = std::clamp(value/scale,-1.0,1.0);
    if(potential) return t<0 ? blend({52,65,83,255},{99,144,255,255},-t) : blend({52,65,83,255},amber,t);
    t = std::max(0.0,t);
    if(t<0.5) return blend({20,40,71,255},cyan,t*2);
    return blend(cyan,{255,225,129,255},(t-0.5)*2);
}

// Хранит только графические ресурсы поверхности и карты, не меняя физическую модель.
struct View {
    Mesh mesh = {};
    Model model = {};
    Texture2D map = {};
    std::vector<Color> pixels;
    bool ready = false;

    // Освобождает ресурсы перед сменой сетки или закрытием окна.
    void clear() {
        if(ready) {UnloadModel(model); UnloadTexture(map); ready = false;}
        mesh = {}; model = {}; map = {};
    }

    // Создаёт индексированную сетку поверхности и текстуру карты.
    void build(const Simulation& sim) {
        clear();
        int n = sim.p.intervals,side = n+1;
        mesh.vertexCount = side*side;
        mesh.triangleCount = 2*n*n;
        mesh.vertices = static_cast<float*>(MemAlloc(mesh.vertexCount*3*sizeof(float)));
        mesh.colors = static_cast<unsigned char*>(MemAlloc(mesh.vertexCount*4));
        mesh.indices = static_cast<unsigned short*>(MemAlloc(mesh.triangleCount*3*sizeof(unsigned short)));
        double spatialScale = 10/std::max(sim.p.width,sim.p.height);
        for(int y=0;y<side;++y) for(int x=0;x<side;++x) {
            int j = sim.index(x,y);
            mesh.vertices[3*j] = static_cast<float>(sim.coordinateX(x)*spatialScale);
            mesh.vertices[3*j+1] = 0;
            mesh.vertices[3*j+2] = static_cast<float>(sim.coordinateY(y)*spatialScale);
            for(int c=0;c<4;++c) mesh.colors[4*j+c] = 255;
        }
        int k = 0;
        for(int y=0;y<n;++y) for(int x=0;x<n;++x) {
            int j = sim.index(x,y);
            mesh.indices[k++] = static_cast<unsigned short>(j);
            mesh.indices[k++] = static_cast<unsigned short>(j+side);
            mesh.indices[k++] = static_cast<unsigned short>(j+1);
            mesh.indices[k++] = static_cast<unsigned short>(j+1);
            mesh.indices[k++] = static_cast<unsigned short>(j+side);
            mesh.indices[k++] = static_cast<unsigned short>(j+side+1);
        }
        UploadMesh(&mesh,true);
        model = LoadModelFromMesh(mesh);
        Image image = GenImageColor(side,side,BLACK);
        map = LoadTextureFromImage(image);
        UnloadImage(image);
        SetTextureFilter(map,TEXTURE_FILTER_BILINEAR);
        pixels.resize(side*side);
        ready = true;
    }

    // Обновляет высоты, цвета и карту по текущей плотности или потенциалу.
    void update(const Simulation& sim,bool potential,double scale,double gain) {
        int side = sim.p.intervals+1;
        for(int y=0;y<side;++y) for(int x=0;x<side;++x) {
            int j = sim.index(x,y);
            double value = potential ? sim.potential[j] : std::norm(sim.psi[j]);
            Color color = colorFor(value,scale,potential);
            mesh.vertices[3*j+1] = static_cast<float>(gain*value/scale);
            mesh.colors[4*j] = color.r; mesh.colors[4*j+1] = color.g;
            mesh.colors[4*j+2] = color.b; mesh.colors[4*j+3] = 255;
            pixels[(side-1-y)*side+x] = color;
        }
        UpdateMeshBuffer(mesh,0,mesh.vertices,mesh.vertexCount*3*sizeof(float),0);
        UpdateMeshBuffer(mesh,3,mesh.colors,mesh.vertexCount*4,0);
        UpdateTexture(map,pixels.data());
    }
};

// Рисует рамку ямы и метки осей в трёхмерной сцене.
void drawWell(const Simulation& sim,double gain) {
    float factor = static_cast<float>(10/std::max(sim.p.width,sim.p.height));
    float a = static_cast<float>(sim.p.width/2)*factor,b = static_cast<float>(sim.p.height/2)*factor;
    Color grid = {40,57,77,255};
    for(int j=0;j<=8;++j) {
        float x = -a+2*a*j/8,y = -b+2*b*j/8;
        DrawLine3D({x,-0.015f,-b},{x,-0.015f,b},grid);
        DrawLine3D({-a,-0.015f,y},{a,-0.015f,y},grid);
    }
    float h = static_cast<float>(gain*1.12);
    Vector3 corners[] = {{-a,0,-b},{a,0,-b},{a,0,b},{-a,0,b}};
    for(int j=0;j<4;++j) {
        Vector3 top = corners[j]; top.y = h;
        Vector3 next = corners[(j+1)%4]; next.y = h;
        DrawLine3D(corners[j],corners[(j+1)%4],amber);
        DrawLine3D(corners[j],top,Fade(amber,0.55f));
        DrawLine3D(top,next,Fade(amber,0.55f));
    }
    DrawLine3D({-a-0.25f,0,-b-0.25f},{a+0.6f,0,-b-0.25f},cyan);
    DrawLine3D({-a-0.25f,0,-b-0.25f},{-a-0.25f,0,b+0.6f},cyan);
}

// Показывает линейную цветовую шкалу с физическими значениями её концов.
void legend(Rectangle box,double scale,bool potential) {
    int columns = static_cast<int>(box.width);
    for(int i=0;i<columns;++i) {
        double t = static_cast<double>(i)/std::max(1,columns-1);
        double value = potential ? (2*t-1)*scale : t*scale;
        DrawRectangle(static_cast<int>(box.x)+i,static_cast<int>(box.y),1,static_cast<int>(box.height),colorFor(value,scale,potential));
    }
    text(TextFormat("%.4g",potential ? -scale : 0),box.x,box.y+box.height+6,14,muted);
    text(TextFormat("%.4g",scale),box.x+box.width-58,box.y+box.height+6,14,muted);
}

// Создаёт окно, обрабатывает настройки и запускает двумерный эксперимент.
int main(int argc,char** argv) {
    bool smoke = argc>1 && std::string(argv[1])=="--smoke";
    SetConfigFlags(FLAG_WINDOW_RESIZABLE|FLAG_MSAA_4X_HINT);
    InitWindow(1440,960,"Quant | 2D quantum wave packet");
    if(!IsWindowReady()) return 1;
    SetWindowMinSize(1360,960);
    SetTargetFPS(60);
    std::vector<int> glyphs;
    for(int i=32;i<127;++i) glyphs.push_back(i);
    for(int i=0x400;i<=0x45f;++i) glyphs.push_back(i);
    for(int i:{0x00ab,0x00bb,0x2013,0x2014,0x2212}) glyphs.push_back(i);
    font = LoadFontEx(TextFormat("%sassets/DejaVuSans.ttf",GetApplicationDirectory()),22,glyphs.data(),static_cast<int>(glyphs.size()));
    SetTextureFilter(font.texture,TEXTURE_FILTER_BILINEAR);
    GuiSetFont(font);
    GuiSetStyle(DEFAULT,TEXT_SIZE,15);
    GuiSetStyle(DEFAULT,BASE_COLOR_NORMAL,0x27384eff);
    GuiSetStyle(DEFAULT,BASE_COLOR_FOCUSED,0x38566fff);
    GuiSetStyle(DEFAULT,BASE_COLOR_PRESSED,0x247e88ff);
    GuiSetStyle(DEFAULT,BORDER_COLOR_NORMAL,0x49627cff);
    GuiSetStyle(DEFAULT,TEXT_COLOR_NORMAL,ColorToInt(ink));
    GuiSetStyle(DEFAULT,TEXT_COLOR_FOCUSED,ColorToInt(cyan));
    GuiSetStyle(DEFAULT,TEXT_COLOR_PRESSED,0xffffffff);

    Parameters draft;
    Simulation sim;
    View view;
    view.build(sim);
    Diagnostics stats = sim.measure();
    double initialEnergy = stats.energy;
    double xFraction = -0.3,yFraction = -0.1,sigmaXFraction = 0.05625,sigmaYFraction = 0.075;
    double count = 3,speed = 4,gain = 3;
    int tab = 0,grid = 2,quantity = 0,display = 0;
    bool running = false,autoScale = true,wire = false;
    double scale = stats.maximum;
    double yaw = 0.78,pitch = 0.72,distance = 17;
    RenderTexture2D target = {};
    int targetWidth = 0,targetHeight = 0;
    std::string message = "Измените настройки и нажмите «Применить / сброс». Пробел: запуск / пауза.";
    const int grids[] = {64,96,128,192};
    // Пересоздаёт модель и графическую сетку после подтверждения настроек.
    auto apply = [&]() {
        try {
            Parameters p = draft;
            p.intervals = grids[grid]; p.count = static_cast<int>(std::round(count));
            p.x0 = xFraction*p.width; p.y0 = yFraction*p.height;
            p.sigmaX = sigmaXFraction*p.width; p.sigmaY = sigmaYFraction*p.height;
            p.radius = std::max(p.radius,2.5*std::max(p.width,p.height)/p.intervals);
            Simulation next(p);
            sim = std::move(next);
            view.build(sim);
            stats = sim.measure(); initialEnergy = stats.energy;
            scale = quantity==0 ? stats.maximum : 1e-12;
            if(quantity==1) for(double value:sim.potential) scale = std::max(scale,std::abs(value));
            running = false;
            message = "Применено. Система замкнута: вероятность не выходит через внешние стенки.";
        } catch(const std::exception& error) { message = std::string("Ошибка: ")+error.what(); }
    };
    if(smoke && argc>2) quantity = std::atoi(argv[2])==1 ? 1 : 0;
    if(smoke && argc>3) display = 1;
    if(smoke && argc>4) {draft.strength = -1; apply();}
    int frames = 0;
    while(!WindowShouldClose()) {
        if(IsKeyPressed(KEY_SPACE)) running = !running;
        if(running || (smoke && frames<20)) {
            for(int j=0;j<static_cast<int>(speed);++j) sim.step();
        }
        stats = sim.measure();
        int width = GetScreenWidth(),height = GetScreenHeight();
        Rectangle scene = {352,140,static_cast<float>(width-372),static_cast<float>(height-300)};
        bool overScene = CheckCollisionPointRec(GetMousePosition(),scene);
        if(overScene && display==0) {
            if(IsMouseButtonDown(MOUSE_BUTTON_LEFT)) {
                Vector2 delta = GetMouseDelta();
                yaw -= delta.x*0.008; pitch = std::clamp(pitch+delta.y*0.006,0.12,1.45);
            }
            distance = std::clamp(distance-GetMouseWheelMove()*1.0,8.0,38.0);
        }
        Camera3D camera = {};
        camera.target = {0,quantity==0 ? 0.7f : 0.0f,0};
        camera.position = {static_cast<float>(distance*std::cos(pitch)*std::sin(yaw)),
            camera.target.y+static_cast<float>(distance*std::sin(pitch)),static_cast<float>(distance*std::cos(pitch)*std::cos(yaw))};
        camera.up = {0,1,0}; camera.fovy = 43; camera.projection = CAMERA_PERSPECTIVE;

        BeginDrawing();
        ClearBackground(background);
        text("QUANT / 2D",24,19,28,cyan);
        text("Волновой пакет в прямоугольной яме с решёткой N x N гауссовых потенциалов",352,22,20);
        text("hbar = 1, m = 1   |   Стенки: psi = 0   |   Высота поверхности — значение функции, не третья координата частицы",352,55,14,muted);
        DrawRectangleRounded({16,81,318,791},0.03f,6,panel);
        GuiToggleGroup({29,95,89,29},"Яма;Пакет;Расчёт",&tab);
        draft.radius = std::max(draft.radius,2.5*std::max(draft.width,draft.height)/grids[grid]);
        if(tab==0) {
            slider("Размер ямы dX (по оси X)",149,draft.width,4,12,0.05);
            slider("Размер ямы dY (по оси Y)",210,draft.height,4,12,0.05);
            slider("N: потенциалов по каждой оси",271,count,1,8,1);
            slider("Сила одного потенциала g",332,draft.strength,-3,3,0.05);
            slider("Ширина одного купола a",393,draft.radius,2.5*std::max(draft.width,draft.height)/grids[grid],1.2,0.005);
            text(TextFormat("Всего особенностей: %d",static_cast<int>(count)*static_cast<int>(count)),30,467,16,cyan);
            text("Центры равномерно внутри ямы.",30,504,14,muted);
            text("g > 0: отталкивающие купола",30,535,14,amber);
            text("g < 0: притягивающие впадины",30,562,14,{132,166,255,255});
            text("g — интеграл ОДНОГО гауссиана.",30,606,14,muted);
            if(GuiButton({30,646,83,30},"g = 0")) draft.strength = 0;
            if(GuiButton({127,646,83,30},"g = +1")) draft.strength = 1;
            if(GuiButton({224,646,83,30},"g = -1")) draft.strength = -1;
            text("Ширина автоматически не меньше",30,708,14,muted);
            text("2.5 шага самой грубой оси сетки.",30,735,14,muted);
            text("Близкие купола могут перекрываться.",30,772,14,muted);
        } else if(tab==1) {
            slider("Начальный центр x0 / dX",149,xFraction,-0.42,0.42,0.005);
            slider("Начальный центр y0 / dY",210,yFraction,-0.42,0.42,0.005);
            slider("Ширина пакета sigmaX / dX",271,sigmaXFraction,0.035,0.18,0.001);
            slider("Ширина пакета sigmaY / dY",332,sigmaYFraction,0.035,0.18,0.001);
            slider("Начальный импульс kx",393,draft.kx,-8,8,0.05);
            slider("Начальный импульс ky",454,draft.ky,-8,8,0.05);
            text("kx > 0: движение к +X",30,532,15,muted);
            text("ky > 0: движение к +Y",30,562,15,muted);
            text("Узкий пакет быстрее расплывается.",30,608,14,muted);
            text("Отражения от стенок и решётки",30,648,14,muted);
            text("создают интерференционный узор.",30,675,14,muted);
            text("Пакет — одна квантовая частица.",30,723,14,cyan);
            text("Поверхность показывает вероятности.",30,750,14,muted);
        } else {
            slider("Шаг модельного времени dt",149,draft.dt,0.0001,0.004,0.0001);
            text("Интервалы по каждой оси",30,218,15);
            GuiComboBox({30,245,279,32},"64;96;128;192",&grid);
            slider("Шагов на кадр (скорость)",310,speed,1,40,1);
            slider("Высота 3D-поверхности",371,gain,0.5,6,0.1);
            GuiCheckBox({30,444,18,18},"Автомасштаб высоты и цвета",&autoScale);
            GuiCheckBox({30,482,18,18},"Каркас поверх 3D-поверхности",&wire);
            text(TextFormat("Подготовленный шаг X: %.4f",draft.width/grids[grid]),30,542,15,muted);
            text(TextFormat("Подготовленный шаг Y: %.4f",draft.height/grids[grid]),30,572,15,muted);
            text("При грубой сетке минимальная",30,620,14,muted);
            text("ширина купола увеличивается.",30,647,14,muted);
            text("Проверяйте сходимость:",30,692,15,cyan);
            text("сгущайте сетку и уменьшайте dt.",30,724,14,muted);
            text("Энергия имеет ошибку расщепления.",30,759,14,muted);
        }
        if(GuiButton({30,822,279,34},"Применить / сброс")) apply();
        if(GuiButton({352,84,120,31},running ? "Пауза" : "Запуск")) running = !running;
        if(GuiButton({483,84,124,31},"Один шаг")) {running = false; sim.step(); stats = sim.measure();}
        if(GuiButton({618,84,140,31},"Сброс камеры")) {yaw = 0.78; pitch = 0.72; distance = 17;}
        int oldQuantity = quantity;
        GuiToggleGroup({777,84,116,31},"Плотность;Потенциал",&quantity);
        GuiToggleGroup({1035,84,91,31},"3D;Сверху",&display);
        if(quantity!=oldQuantity) {
            scale = quantity==0 ? stats.maximum : 1e-12;
            if(quantity==1) for(double value:sim.potential) scale = std::max(scale,std::abs(value));
        }
        double currentMax = stats.maximum;
        if(quantity==1) {currentMax = 0; for(double value:sim.potential) currentMax = std::max(currentMax,std::abs(value));}
        if(autoScale) scale = currentMax;
        scale = std::max(scale,1e-12);
        view.update(sim,quantity==1,scale,gain);
        if(targetWidth!=static_cast<int>(scene.width) || targetHeight!=static_cast<int>(scene.height)) {
            if(target.texture.id) UnloadRenderTexture(target);
            targetWidth = static_cast<int>(scene.width); targetHeight = static_cast<int>(scene.height);
            target = LoadRenderTexture(targetWidth,targetHeight);
            SetTextureFilter(target.texture,TEXTURE_FILTER_BILINEAR);
        }
        BeginTextureMode(target);
        ClearBackground(panel);
        if(display==0) {
            BeginMode3D(camera);
            DrawModel(view.model,{0,0,0},1,WHITE);
            if(wire) DrawModelWires(view.model,{0,0,0},1,Fade({9,21,34,255},0.45f));
            drawWell(sim,gain);
            EndMode3D();
            float factor = static_cast<float>(10/std::max(sim.p.width,sim.p.height));
            Vector2 labelX = GetWorldToScreenEx({static_cast<float>(sim.p.width/2)*factor+0.6f,0,-static_cast<float>(sim.p.height/2)*factor-0.25f},camera,targetWidth,targetHeight);
            Vector2 labelY = GetWorldToScreenEx({-static_cast<float>(sim.p.width/2)*factor-0.25f,0,static_cast<float>(sim.p.height/2)*factor+0.6f},camera,targetWidth,targetHeight);
            text("+X",labelX.x,labelX.y,17,cyan); text("+Y",labelY.x,labelY.y,17,cyan);
            text("ЛКМ + движение: вращать  |  Колесо: приближать",20,20,15,muted);
        } else {
            float availableWidth = targetWidth-130.0f,availableHeight = targetHeight-110.0f;
            float factor = std::min(availableWidth/static_cast<float>(sim.p.width),availableHeight/static_cast<float>(sim.p.height));
            Rectangle mapBox = {(targetWidth-static_cast<float>(sim.p.width)*factor)/2,(targetHeight-static_cast<float>(sim.p.height)*factor)/2,
                static_cast<float>(sim.p.width)*factor,static_cast<float>(sim.p.height)*factor};
            DrawTexturePro(view.map,{0,0,static_cast<float>(view.map.width),static_cast<float>(view.map.height)},mapBox,{0,0},0,WHITE);
            DrawRectangleLinesEx(mapBox,2,amber);
            for(int tick=0;tick<=4;++tick) {
                float fraction = tick/4.0f;
                text(TextFormat("%.2g",-sim.p.width/2+fraction*sim.p.width),mapBox.x+fraction*mapBox.width-12,mapBox.y+mapBox.height+12,14,muted);
                text(TextFormat("%.2g",sim.p.height/2-fraction*sim.p.height),mapBox.x-48,mapBox.y+fraction*mapBox.height-7,14,muted);
            }
            text("X",mapBox.x+mapBox.width+13,mapBox.y+mapBox.height+12,16,cyan);
            text("Y",mapBox.x-47,mapBox.y-25,16,cyan);
        }
        text(quantity==0 ? "Плотность |psi(x,y,t)|^2" : "Потенциал U(x,y)",20,static_cast<float>(targetHeight-33),18,ink);
        EndTextureMode();
        DrawTextureRec(target.texture,{0,0,static_cast<float>(targetWidth),-static_cast<float>(targetHeight)},{scene.x,scene.y},WHITE);
        text(TextFormat("t = %.4f   |   Применено: %.2f x %.2f, N = %d, g = %.3g, a = %.3g",sim.time,sim.p.width,sim.p.height,sim.p.count,sim.p.strength,sim.p.radius),352,static_cast<float>(height-147),16,cyan);
        legend({static_cast<float>(width-309),static_cast<float>(height-137),285,12},scale,quantity==1);
        text(TextFormat("Норма: %.10f    <E>: %.6f    Изменение <E>: %+.2e",stats.norm,stats.energy,stats.energy-initialEnergy),352,static_cast<float>(height-108),17);
        text(TextFormat("<x>: %.4f    <y>: %.4f    P(x<0): %.4f    P(y<0): %.4f",stats.x,stats.y,stats.left,stats.bottom),352,static_cast<float>(height-76),16,muted);
        text(TextFormat("Сетка: %d x %d интервалов    hx: %.4f    hy: %.4f    dt: %.4f",sim.p.intervals,sim.p.intervals,sim.dx,sim.dy,sim.p.dt),352,static_cast<float>(height-46),15,muted);
        text(message.c_str(),24,static_cast<float>(height-22),13,muted);
        EndDrawing();
        ++frames;
        if(smoke && frames==8) view.build(sim);
        if(smoke && frames==12) SetWindowSize(1360,960);
        if(smoke && frames==16) SetWindowSize(1440,960);
        if(smoke && frames==24) {TakeScreenshot(quantity==0 ? "smoke-density.png" : "smoke-potential.png"); break;}
    }
    if(target.texture.id) UnloadRenderTexture(target);
    view.clear();
    UnloadFont(font);
    CloseWindow();
    return 0;
}
